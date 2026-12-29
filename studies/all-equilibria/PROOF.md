# Which predictions and hidden motions does a record force?

[English overview](README.md) · [Exact calculation](check.py)

## Abstract

Which predictions and motions are common to every reversible Markov realization of a stationary record? We characterize the possible **one-time laws** of the entire prediction vector. Each must have the reflected second moments of the record and admit exchangeable pairs with prescribed conditional means at arbitrarily short times. Together these conditions suffice, even in infinite prediction dimension. In finite dimension we relate this result to the existing monotone-field test for equilibrium and obtain dual bounds on prediction averages. For a two-color lamp the third moment of the rate into blue, conditional on red, ranges from $100/3$ to $42$.

A prediction law can conceal different jump flows. For prescribed finite support we give a necessary and sufficient condition for the prediction itself to be a Markov factor in **every** realization of that law. It depends on linear independence of the possible displacements at each point. Two records of rank seven each force a unique eight-point prediction law. One forces the eight-state chain, the other admits a nine-state machine in which the prediction process fails to be Markov. For the sensor of Dobrynin and Stroujkova, a product of switching rates is fixed on every color-changing edge even when the four-state mechanism is not forced. Outside equilibrium we obtain the exact per-step dissipation cost of two statistics of three readings in discrete time. When this minimum is positive a hidden midpoint imposes a uniform extra cost on every finite continuous-time realization. An example gives a finite-sample test from independent triples.

[Prediction laws](#1-setting-and-results) · [Sharp lamp bounds](#61-the-exact-range-of-a-third-moment) · [Finite supports and motion](#71-when-predictions-must-move-as-a-markov-chain) · [The sensor](#73-a-switching-sensor) · [Three readings and dissipation](#74-dissipation-from-three-readings) · [Relation to prior work](#8-relation-to-prior-work)

## 1. Setting and results

An **equilibrium machine** consists of a standard Borel probability space $(S,\pi)$, a measurable letter map to a finite alphabet and a strongly continuous semigroup $P_t$ of self-adjoint Markov operators on real $L^2(\pi)$. Reversal leaves each hidden state in place. Its record is the letter of the stationary process. A **word** $w=i_0u_1i_1\cdots u_ki_k$ has letters $i_j$ and gaps $u_j\ge0$. Write $M_i$ for multiplication by the indicator of letter $i$ and

$$
 h_w=M_{i_0}P_{u_1}M_{i_1}\cdots P_{u_k}M_{i_k}1
$$

for the conditional probability of $w$ given the present hidden state. Let $W$ be the countable set of words with rational gaps, with the empty word included and $h_\varnothing=1$. The **prediction vector** of a hidden state $s$ is $z(s)=(h_w(s))_{w\in W}$ in the compact metrizable space $X=[0,1]^W$. Throughout, $P$ is the law of a stationary record that is continuous in probability. Every machine has such a record, because its semigroup is strongly continuous. Let

$$
 \mathcal M(P)\subset\mathrm{Prob}(X)
$$

be the set of laws of $z$ under $\pi$ in all equilibrium machines producing $P$. Reversibility gives

```math
 \int h_vh_w\,d\pi=P(\bar v\,w), \qquad\text{(1)}
```

where the empty word makes no observation. For two nonempty words, $\bar v w$ is the word $v$ read backward followed by $w$, with their starting letters placed at one time. It has probability zero if those letters differ. Thus the Gram matrix of the $h_w$ depends on $P$ alone.

All identities of random variables and state maps are up to stationary null sets. A **letter-preserving Markov factor** with generator $L$ and stationary masses $p$ is a measurable map $\phi$ pushing $\pi$ to $p$, preserving the displayed letter and satisfying $P_t(u\circ\phi)=(e^{tL}u)\circ\phi$ for every state function $u$ and each $t\ge0$. This conditions on the full hidden present.

**Theorem 1 (prescribed prediction law).** For a probability $\mu$ on $X$ the following are equivalent.

1. $\mu\in\mathcal M(P)$.
2. $\mu$ occurs for a machine with state space $X$, stationary law $\mu$ and prediction vector $x$ at $\mu$-almost every $x$.
3. $`\int x_vx_w\,d\mu=P(\bar vw)`$ for all $v,w\in W$, and there are rational times $h\downarrow0$ and exchangeable pairs $(X_0,X_h)$ with marginal $\mu$ satisfying

```math
 \mathbb E[(X_h)_w\mid X_0]=\sum_i (X_0)_{i\,h\,w}\qquad(w\in W). \qquad\text{(2)}
```

Here $ihw$ reads $i$, waits $h$ and then reads $w$. For $w=\varnothing$ this just reads $i$. No consistency between the couplings at different times is assumed. If these conditions hold, pairs satisfying (2) exist for every rational $h>0$. The set $\mathcal M(P)$ is convex and compact. It is nonempty exactly when $P$ has an equilibrium machine.

Now assume the finite-dimensional case. The record has the representation of the [resource study, equation (1)](../resource-tradeoffs/PROOF.md#symmetric-targets): a Euclidean space $V$ of dimension $r$, a unit vector $e$, a symmetric $Q\le0$ with $Qe=0$, orthogonal letter projections $E_i$ summing to $I$, word vectors spanning $V$, and

$$
 P(i_0u_1i_1\cdots u_ki_k)=\langle e,E_{i_0}e^{u_1Q}E_{i_1}\cdots e^{u_kQ}E_{i_k}e\rangle .
$$

Choose a basis of word vectors $v_j$ grouped by initial letter and including the nonzero $E_i e$. The [compact set of the resource study](../resource-tradeoffs/PROOF.md#symmetric-targets) is the disjoint union of

```math
 K_i=\{x\in E_iV:\langle x,e\rangle=1,\quad 0\le\langle x,v_j\rangle\le1\ \text{for all }j\}.
```

In dual coordinates these are cubes, possibly points. Write $K=\bigcup_i K_i$. The Gram identity makes the map $J:g_w\mapsto h_w$ an isometry, with $Je=1$, $M_iJ=JE_i$ and $P_tJ=Je^{tQ}$ by prefixing words. The finitely many basis coordinates define $z$ by $Jv=\langle z,v\rangle$. The first two identities and the bounds on word probabilities put $z$ in $K$ almost surely. Thus $z$ and the countable list determine one another. We regard $\mathcal M=\mathcal M(P)$ as a set of probabilities on $K$. A map $f:K\to V$ is **monotone** if $(f(x)-f(y))\cdot(x-y)\ge0$ for all $x,y\in K$.

**Theorem 2 (finite prediction dimension).** A probability $\mu$ on $K$ belongs to $\mathcal M$ if and only if

```math
 \int xx^*\,d\mu=I
 \qquad\text{and}\qquad
 \int f(x)\cdot Qx\,d\mu\le0\ \text{ for every continuous monotone } f. \qquad\text{(3)}
```

It is enough to test monotone maps polynomial on each $K_i$. The [equilibrium existence test](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/equilibrium-test/proofs/tension.md) uses the same moment and drift conditions with a polynomial field on a containing ball and an existential quantifier over $\mu$. [Section 8](#8-relation-to-prior-work) explains what also follows from that proof for fixed $\mu$.

**Theorem 3 (certificates).** For continuous $g:K\to\mathbb R$,

```math
 \sup_{\mu\in\mathcal M}\int g\,d\mu=
 \inf_{H,f}\ \max_{x\in K}\big[g(x)-x^*Hx+\mathrm{tr}H-f(x)\cdot Qx\big], \qquad\text{(4)}
```

over symmetric $H$ and blockwise polynomial monotone $f$, with supremum $-\infty$ over the empty set. In particular $P$ has no equilibrium machine if and only if some such pair satisfies $x^*Hx-\mathrm{tr}H+f(x)\cdot Qx>0$ throughout $K$. If $g$ is blockwise polynomial, (4) is the limit of a decreasing sequence of semidefinite programs.

**Theorem 4 (when a finite chain is forced).** Let $\dim V=r$ and $\mathcal M\ne\varnothing$. The following are equivalent.

1. Some chain with exactly $r$ states of positive mass is a letter-preserving Markov factor of every equilibrium machine producing $P$.
2. $\mathcal M$ consists of one law, and that law is supported on exactly $r$ points of positive mass.
3. There is a set $Z\subset K$ of $r$ points such that for every $\varepsilon>0$ some symmetric $H$ and blockwise polynomial monotone $f$ satisfy

$$
 \mathrm{dist}(x,Z)\le\varepsilon+x^*Hx-\mathrm{tr}H+f(x)\cdot Qx\qquad(x\in K). \qquad\text{(5)}
$$

[Theorem 6](#71-when-predictions-must-move-as-a-markov-chain) treats larger finite supports, where uniqueness of the law alone can fail to force a factor. Under the conditions of Theorem 4, $r$ is the least number of states among equilibrium machines, and the factor is the chain on $Z$ with masses $|x|^{-2}$ and rates $\langle x,Qy\rangle/|y|^2$ from $x$ to $y\ne x$.

**Theorem 5 (three states).** Let an irreducible equilibrium chain have red states $1,2$ and blue state $3$, with different rates from the two red states into blue. No three-state chain is a letter-preserving Markov factor of every equilibrium machine with this color law. Four states are enough for an irreducible chain to be forced by two colors.

## 2. Proof of Theorem 1

*A machine gives the pairs.* The first identity in item 3 is (1). For a stationary machine let $X_0,X_h$ be its prediction vectors at times $0,h$. Reversibility makes the pair exchangeable. Conditional on the hidden state at time zero, the mean of $`(X_h)_w`$ is $`P_hh_w=\sum_iM_iP_hh_w=\sum_ih_{ihw}`$. This is a function of $X_0$, so (2) follows.

*The space of predictions.* Conversely assume item 3. Let $V$ be the closed span in $L^2(\mu)$ of the coordinates $x_w$. Their Gram matrix is that of the predictions in the law $P$. Write $V_P$ for the Hilbert space generated by abstract word vectors $g_w$ with this Gram matrix, $E_i$ for the letter projections and $B(t)$ for the operator that prefixes a wait $t$, so $B(t)g_w=\sum_ig_{itw}$. Then $Jg_w=x_w$ defines an isometry from $V_P$ onto $V$. The empty-word coordinate equals one almost surely since it belongs to $[0,1]$ and has second moment one. For the letter coordinates, $`\int x_i^2\,d\mu=\int x_i\,d\mu`$ and $0\le x_i\le1$ give $`x_i\in\{0,1\}`$ almost surely. The Gram matrix also gives $\sum_ix_i=1$ and $x_ix_w=0$ when $w$ starts with another letter. Hence multiplication by $x_i$ on $V$ is $JE_iJ^{-1}$. Equation (2) says that conditional expectation satisfies

$$
 G_hJ=JB(h),\qquad (G_hu)(x)=\mathbb E[u(X_h)\mid X_0=x], \qquad\text{(6)}
$$

on the word vectors, for the times $h$ of the given sequence.

The operators $B(h)$ are determined by $P$ for every rational $h\ge0$. Indeed $`\langle g_v,B(h)g_w\rangle=P(\bar v\,h\,w)`$, the probability of the backward word $\bar v$, a wait $h$ and then $w$. Taking one word empty in item 3 gives reversal invariance for rational words. Sums over an unspecified letter remove that observation, including at coincident times. Hence $B(h)$ is symmetric on the span of the word vectors and is well defined there: a null vector is orthogonal to every $B(h)g_w$. These operators satisfy $B(h)B(k)=B(h+k)$, and $`\|B(h)g_w\|^2=P(\bar w\,2h\,w)\le1`$. For $u$ in the span, $`\|B(h)u\|^2=\langle u,B(2h)u\rangle\le\|u\|\,\|B(2h)u\|`$. Iterating this along doublings, with $`\|B(2^nh)u\|`$ bounded in $n$, gives $`\|B(h)u\|\le\|u\|`$. So $B(h)$ extends to a self-adjoint contraction, and $B(h)=B(h/2)^2\ge0$. Continuity in probability gives $\langle g_v,B(h)g_w\rangle\to\langle g_v,g_w\rangle$ as $h\downarrow0$. Therefore $B(h)=e^{hQ}$ for a self-adjoint $Q\le0$, which also defines $B(t)$ for real $t\ge0$. Both sides of (6) are contractions, so (6) holds on all of $V_P$.

*Passing to short times.* Let $\mathcal E_h(u)=h^{-1}\langle u,(I-G_h)u\rangle$. This is a nonnegative quadratic form on $L^2(\mu)$, and exchangeability gives $\mathcal E_h(u)=\frac1{2h}\mathbb E|u(X_0)-u(X_h)|^2$. It decreases when $u$ is replaced by $(0\vee u)\wedge1$, and it vanishes on constants. By compactness of $\Gamma$-convergence on a separable metric space, a subsequence has a $\Gamma$-limit $\mathcal E$ in the norm topology. The limit is a lower semicontinuous nonnegative extended quadratic form. Scaling recovery sequences in both directions gives homogeneity. The parallelogram identity for recovery sequences of $u,v$ gives $\mathcal E(u+v)+\mathcal E(u-v)\le 2\mathcal E(u)+2\mathcal E(v)$. Apply it to $u+v,u-v$ for the reverse inequality. No convergence of semigroup products is used. Applying the contraction to a recovery sequence shows that $\mathcal E$ has the same contraction property, and $\mathcal E(1)=0$.

Let $v\in D(Q)$ and put $q_h=(Jv-JB(h)v)/h$. Then $q_h\to q=-JQv$ in norm. By (6), $\mathcal E_h(u)-2\langle q_h,u\rangle=\mathcal E_h(u-Jv)-\langle q_h,Jv\rangle\ge-\langle q_h,Jv\rangle$. For $u\in L^2(\mu)$ take a recovery sequence to obtain

$$
 \mathcal E(u)-2\langle q,u\rangle\ge-\langle q,Jv\rangle .
$$

The constant sequence $Jv$ gives $\mathcal E(Jv)\le\lim\mathcal E_h(Jv)=\langle q,Jv\rangle$. The choice $u=Jv$ in the display gives the reverse inequality. Thus $Jv$ minimizes $\mathcal E(u)-2\langle q,u\rangle$. The first variation is

$$
 \mathcal E(Jv,u)=-\langle JQv,u\rangle\qquad(u\in D(\mathcal E)). \qquad\text{(7)}
$$

*The domain is dense.* For $\lambda>0$ the vector $`\lambda(\lambda-Q)^{-1}g_w=\lambda\int_0^\infty e^{-\lambda t}B(t)g_w\,dt`$ lies in $D(Q)$. Its image under $J$ has values in $[0,1]$, since $JB(t)g_w$ is an $L^2$ limit of such functions $\sum_ix_{ihw}$. It converges to $x_w$ as $\lambda\to\infty$. Bounded functions in the domain of a form with the contraction property are closed under products. Indeed the difference formula and recovery give $\mathcal E(\theta(u))\le L^2\mathcal E(u)$ for every $L$-Lipschitz $\theta$. Take a Lipschitz extension of the square on the bounded range and polarize. Products of uniformly bounded sequences converging in $L^2$ converge in $L^2$, so the closure of $D(\mathcal E)$ contains every polynomial in the coordinates. By Stone–Weierstrass it is $L^2(\mu)$.

*The machine.* A densely defined closed form with this contraction property is a Dirichlet form. It generates a strongly continuous self-adjoint Markov semigroup $T_t$ on $L^2(X,\mu)$, conservative because $\mathcal E(1)=0$. Equation (7) says that the generator $A$ satisfies $AJv=JQv$ on $D(Q)$. For $v\in D(Q)$ the function $JB(t)v$ solves $u'=Au$, so $T_tJ=JB(t)$ there and then on all of $V_P$. Multiplying out a word gives the law $P$, and the conditional probability of $w$ given the state $x$ is $(Jg_w)(x)=x_w$. This proves item 2. Item 2 implies item 1. The first step then gives pairs for every rational $h$.

*Convexity and compactness.* Both the Gram identity and the existence of an exchangeable pair satisfying (2) are preserved by mixtures. Let $\mu_n\to\mu$ in $\mathcal M(P)$. For each rational $h$ take a convergent subsequence of the pairs. Equation (2) can be tested with continuous functions of $X_0$, and its two sides are continuous coordinates. It therefore holds in the limit, and item 3 applies to $\mu$. The space $\mathrm{Prob}(X)$ is compact. $\square$

The state space of a machine is generally larger than its space of prediction vectors, and $z$ of the original hidden process need not be Markov. Item 2 supplies a different Markov process with the same law of $z$ at one time and the same record.

## 3. Proof of Theorem 2

*Necessity.* The first condition is (1) in coordinates. For a machine and a continuous monotone $f$, put $B(h)=e^{hQ}$. Conditioning at time zero and then exchanging the two times gives

```math
 \int f(x)\cdot\frac{B(h)x-x}{h}\,d\mu
 =\frac1h\mathbb E\,f(X_0)\cdot(X_h-X_0)
 =-\frac1{2h}\mathbb E\,(f(X_h)-f(X_0))\cdot(X_h-X_0)\le0. \qquad\text{(8)}
```

Let $h\downarrow0$.

*A closed cone.* Let $\mathcal F$ be the space of maps $f:K\to V$ that are $C^1$ on each cube. For $x\ne y$ put $\Phi_f(x,y)=(f(x)-f(y))\cdot(x-y)/|x-y|^2$. Let $\widehat K$ be the closure in $K\times K\times S(V)$ of the triples $(x,y,(x-y)/|x-y|)$. It is compact. Different cubes are separated, and each cube is convex. Hence $\Phi_f$ extends continuously to $\widehat K$, with value $\omega\cdot Df(x)\omega$ at a limiting triple $(x,x,\omega)$. The map $f$ is monotone exactly when $\Phi_f\ge0$ on $\widehat K$. Consider the cone of functionals

```math
 \ell_\rho(f)=-\tfrac12\int_{\widehat K}\Phi_f\,d\rho,\qquad \rho\ge0\text{ finite}. \qquad\text{(9)}
```

It is closed for pointwise convergence on $\mathcal F$. Indeed $\Phi_{\mathrm{id}}=1$, so convergence of $\ell_\rho(\mathrm{id})$ bounds the masses of $\rho$, and bounded measures on a compact space have convergent subnets.

*Separation.* Let $\mu$ satisfy (3) for blockwise polynomial monotone maps. Suppose $`\ell_\mu(f)=\int f(x)\cdot Qx\,d\mu`$ is not of the form (9). Separation gives $f\in\mathcal F$ with $\ell_\mu(f)>0\ge\ell_\rho(f)$ for all $\rho$. Point masses show $\Phi_f\ge0$. For small $\varepsilon>0$ the map $`f+\varepsilon\,\mathrm{id}`$ still has $\ell_\mu>0$ and has $\Phi\ge\varepsilon$. Polynomials are dense in $C^1$ on each cube, and $\Phi$ depends continuously on the map in blockwise $C^1$. A close polynomial approximation is monotone and has $\ell_\mu>0$, a contradiction. Thus there is a $\rho$ with

```math
 \int f(x)\cdot Qx\,d\mu=-\tfrac12\int_{\widehat K}\Phi_f\,d\rho\qquad(f\in\mathcal F),
 \qquad \rho(\widehat K)=-2\mathrm{tr}Q . \qquad\text{(10)}
```

*From the representation to a machine.* For functions $u,v$ on $K$ that are $C^1$ on each cube define

```math
 a(u,v)=\frac12\int_{\widehat K}\frac{(u(x)-u(y))(v(x)-v(y))}{|x-y|^2}\,d\rho,
```

using the product of directional derivatives $`\partial_\omega u\,\partial_\omega v`$ on the limiting triples. Write $u\mapsto a(u)$ for the quadratic form. The measure $\rho$ may charge places of zero $\mu$-mass. Take the lower semicontinuous envelope in $L^2(\mu)$,

```math
 \mathcal E(u)=\inf\{\liminf a(u_n):u_n\to u\text{ in }L^2(\mu)\}. \qquad\text{(11)}
```

The parallelogram identity passes to the envelope, first as an inequality from recovery sequences of $u$ and $v$ and then in the other direction after replacing them with $u\pm v$. The form $\mathcal E$ is closed. It is densely defined since its domain contains all blockwise $C^1$ functions, and $\mathcal E(1)=0$. Smooth increasing maps $\theta$ with derivative at most one, vanishing at zero, reduce $a$. Approximating the unit contraction uniformly by such maps and using lower semicontinuity gives the contraction property for $\mathcal E$.

For $v\in V$ let $Jv(x)=\langle x,v\rangle$. The field $`f=u\,v`$ in (10) gives $`a(u,Jv)=-\int u\,JQv\,d\mu`$ for every blockwise $C^1$ function $u$. With $q=-JQv$ we get $a(u)-2\langle q,u\rangle=a(u-Jv)-\langle q,Jv\rangle\ge-\langle q,Jv\rangle$, with equality at $u=Jv$. The linear term is continuous on $L^2(\mu)$. The bound therefore passes to $\mathcal E$, and $\mathcal E(Jv)\le a(Jv)=\langle q,Jv\rangle$. As in Section 2, $Jv$ is a minimizer and $\mathcal E(Jv,u)=-\langle JQv,u\rangle$. The associated semigroup satisfies $T_tJ=Je^{tQ}$. The first condition in (3) makes $J$ an isometry. The definition of $K$ gives $Je=1$ and $M_iJ=JE_i$. The machine on $K$ consequently has the law $P$, with prediction vector $x$ at $\mu$-almost every state $x$. $\square$

We can replace $\rho$ by its average under $(x,y,\omega)\mapsto(y,x,-\omega)$ without changing (10) or (11). Its part over distinct points, weighted by $|x-y|^{-2}$, is then a symmetric jump flow, possibly of infinite total mass. The part over the diagonal is a matrix-valued measure and describes a diffusion before the envelope is taken. For a finite jump flow (10) is [equation (7) of the resource study](../resource-tradeoffs/PROOF.md#4-the-least-mean-number-of-hidden-jumps). The envelope replaces its removal of flow through places of zero occupancy.

## 4. Certificates, computation and approximate records

*Proof of Theorem 3.* If $\mu\in\mathcal M$, integrating the bracket in (4) gives at least $`\int g\,d\mu`$. This proves one inequality. The bracket is affine in $\mu$ after integration and affine in $(H,f)$, which ranges over a convex cone. The probabilities on $K$ are compact. Sion's minimax theorem therefore exchanges the infimum over $(H,f)$ with the supremum over $\mu$. For fixed $\mu$ the infimum is $`\int g\,d\mu`$ if (3) holds and $-\infty$ otherwise. Theorem 2 gives (4). For $g=0$ and $\mathcal M=\varnothing$ the value is $-\infty$, which supplies the strict certificate. Conversely such a certificate contradicts (3).

For computation, let a competitor in (4) have value below $\gamma$. Adding a small multiple of the identity to $f$ preserves this and makes $\omega\cdot Df(x)\omega\ge\varepsilon$ for unit $\omega$ tangent to a cube. It also makes $(f(x)-f(y))\cdot(x-y)$ strictly positive on products of different cubes. On a single convex cube monotonicity is equivalent to the derivative condition. All constraints are now strictly positive polynomials on compact sets given by finitely many polynomial inequalities, with quadratic bounds included in the description. Putinar's theorem represents each by sums of squares of some finite degree. Bounding the degree by $1,2,\ldots$ gives semidefinite programs with decreasing values converging to (4). $\square$

Applying (4) to $g$ and $-g$ gives an interval. For $\mathcal M\ne\varnothing$ a hidden average $`\int g\,d\mu`$ is the same in all machines exactly when the two limiting bounds agree. Neither dual attainment nor a finite stopping rule is required. Quadratic functions $g(x)=x^*Hx$ always have the value $\mathrm{tr}H$. The [variance forced in the foundations study](../foundations/PROOF.md#5-a-property-forced-under-equilibrium) is of this kind.

**Approximate records.** Let a stationary finite jump machine fit the grid of the resource study with total variation error $\xi$ and have hidden dissipation rate at most $s$. Put $\varepsilon=\xi+s\le1$. Use the spanning grid words as the basis defining $K$. Let $z$ be the prediction vector supplied by its [Lemma 1](../resource-tradeoffs/PROOF.md#2-what-a-finite-grid-supplies), using the reversible companion on the same states with the same stationary law. If

$$
 g(x)\le\gamma+x^*Hx-\mathrm{tr}H+f(x)\cdot Qx\quad(x\in K)
$$

with $f$ continuous and monotone, then

```math
 \mathbb E\,g(z)\le\gamma+C\varepsilon^{1/4},\qquad
 \mathbb E\,g(z)\le\gamma+C\varepsilon\ \text{ if }f=0. \qquad\text{(12)}
```

The constant depends on the record, grid and certificate and is uniform over the machines, including their state counts and rates. *Proof.* Lemma 1 gives $\int xx^*d\mu=I+O(\varepsilon)$ and $\mathbb E[z(X_u)\mid X_0]=B(u)z(X_0)+O(\sqrt\varepsilon)$ in $L^2$. Apply the identity in (8) to the companion at time $u$. It gives $`\int f\cdot Qx\,d\mu\le C(u+\sqrt\varepsilon/u)`$. Take $u=\varepsilon^{1/4}$. $\square$

The assertion at $\varepsilon=0$ follows by the exact isometry. In (12) $z$ always uses the reversible companion. The bound is for one fixed certificate, with no uniform bound on the constants along a sequence of improving certificates.

As $\varepsilon\to0$ all weak limit points of the laws of $z$ belong to $\mathcal M$. The moment identity and the pairs at each fixed $h$ pass to the limit by the same estimates. In particular, if a continuous $g$ has one mean over $\mathcal M\ne\varnothing$, then the means of $g(z)$ approach it uniformly over the approximate machines as $\varepsilon\to0$.

## 5. Proof of Theorem 4

*From an atomic law to a factor.* Suppose $`\mathcal M=\{\mu\}`$ and $\mu$ has atoms $x_1,\ldots,x_r$ with masses $p_i$. Since $\sum p_ix_ix_i^*=I$ in dimension $r$, the vectors $v_i=\sqrt{p_i}x_i$ are orthonormal, so $p_i=|x_i|^{-2}$. In every machine with this law $`J(\sqrt{p_i}\,v_i)=p_i\langle z,x_i\rangle`$ equals one on $z=x_i$ and zero on the other atoms. It is the indicator of $`\{z=x_i\}`$. Therefore

```math
 P_t1_{\{z=x_i\}}=J e^{tQ}(\sqrt{p_i}v_i)=\sum_jp_i\langle x_j,e^{tQ}x_i\rangle1_{\{z=x_j\}} .
```

Thus $z$ is a Markov factor with the stated rates. Each $x_i$ lies in one letter cube, so letters are preserved.

*From a factor to an atomic law.* Let a chain with $r$ states be a letter-preserving factor $\phi$ of every machine. Iterating the factor identity through letters and waits shows $h_w=\widehat h_w\circ\phi$, where $\widehat h_w$ is the prediction in the chain. Hence $z$ is a fixed function of $\phi$, and its law is the same in all machines. It has at most $r$ atoms. The identity $\int xx^*d\mu=I$ requires at least $r$.

*Certificates.* If item 2 holds, apply (4) to $g=\mathrm{dist}(\cdot,Z)$, whose maximum over $\mathcal M$ is zero. Conversely (5) shows that every $\mu\in\mathcal M$ is supported on $Z$. The identity $`\int xx^*d\mu=I`$ requires the $`r`$ points to be a basis with every mass positive. Since the matrices $`xx^*`$ are then linearly independent, the masses are unique.

Any machine with $n$ states has at most $n$ prediction vectors and needs $r$ of them to span, so $n\ge r$. The chain on $Z$ attains $r$. $\square$

### Two sufficient tests

Let the record come from a chain whose $r$ states have independent predictions, so $V$ is the space of all functions on its states. Write $1_i$ for the indicator of state $i$ and $\theta_i(z)=J1_i$. In every machine $`\sum_{i:\,\mathrm{letter}(i)=a}\theta_i=1_{\{\mathrm{letter}=a\}}`$ for each $a$, and

```math
 \mathbb E\,\theta_i=p_i,\qquad \mathbb E\,\theta_i\theta_j=p_i\,1_{\{i=j\}}. \qquad\text{(13)}
```

The $\theta_i$ can be negative, because $J$ need not preserve positivity.

- **One-sided test.** If every $1_i$ is a limit of nonnegative combinations of word predictions, then $\theta_i\ge0$. The sum of the $\theta_i$ is one, so $\theta_i^2\le\theta_i$. Equation (13) makes this an equality almost surely. The chain is forced. The [finite-motion study](../finite-motion/PROOF.md#1-a-positive-operation-for-each-waiting-state) constructs such limits.
- **Two-sided test.** Let $\Theta$ be the closed set of vectors supported on a single letter block, with sum one, for which every word prediction is nonnegative. If symmetric numbers $c_{ij}$ make $\sum_{i< j}c_{ij}\theta_i\theta_j$ positive on $\Theta$ away from its coordinate vertices, summing over pairs with the same letter, then the chain is forced. The expectation of this sum is zero by (13). This uses the same prediction for the past and for the future.

The one-sided test makes $\Theta$ a union of simplices, on which every positive $c_{ij}$ works for the second. Section 7 gives a chain passing only the second.

## 6. Proof of Theorem 5

Let the red masses be $m_1,m_2$, the rates into blue $s_1< s_2$ and the stationary flow between the red states $k\ge0$. Put $D=s_2-s_1$. Irreducibility gives $s_1>0$ if $k=0$.

*Conditions for more red states.* Take red states with masses $w_j$ and rates $t_j$ into the single blue state, and symmetric flows among them. Map the functions red, blue and rate-into-blue of the original chain to the corresponding functions. On the original red states the generator applied to the rate function is an affine function $\ell(s)$ of the rate. The part due to motion inside red is

$$
 d(s)=\ell(s)+s^2,\qquad d(s_1)=kD/m_1,\quad d(s_2)=-kD/m_2 .
$$

The three functions are a basis. The map preserves the law if the new red states have the same total mass, first moment and second moment of the rate, and the same drift function $d$. The condition at blue follows from the first and second moments. For three red states in increasing order, if only neighbors are linked inside red, their flows must be

$$
 F_{12}=\frac{w_1d(t_1)}{t_2-t_1},\qquad F_{23}=-\frac{w_3d(t_3)}{t_3-t_2}. \qquad\text{(14)}
$$

The total drift is $\int\ell+\int s^2=0$, the same as in the original chain, so the balance at the middle state is automatic.

*Case $`k>0`$.* For small $\delta>0$ use rates $s_1+\delta^2,\ s_2-\delta,\ s_2+\delta$. The three moment equations determine the masses. By interpolation they have the signs of

$$
 m_1(D^2-\delta^2)-m_2\delta^2,\qquad
 m_2\delta(D-\delta^2)-m_1\delta^2(D+\delta),\qquad
 m_1\delta^2(D-\delta)+m_2\delta(D-\delta^2),
$$

all positive for small $\delta$. By continuity $d>0$ at the first rate and $d<0$ at the last, so the flows (14) are positive.

*Case $`k=0`$.* Now $d(s)=(s-s_1)(s-s_2)$. Use rates $s_1-a,s_1+a,s_2$ with $0< a<\min(s_1,D)$ small. The total drift requires $w_1:w_2=(D-a):(D+a)$. The mean then gives $w_1+w_2=m_1D^2/(D^2-a^2)$, which is smaller than $m_1+m_2$ for small $a$. The first flow is positive and the second is zero.

In both cases there is an equilibrium machine with three different red prediction vectors, distinguished by the derivative at zero of the blue probability. Together with blue, its law of $z$ has four atoms. Here $r=3$, so Theorem 4 excludes a forced three-state chain.

*Four states.* Take the [finite-motion theorem](../finite-motion/PROOF.md#theorem-and-construction) with two red states joined in both directions, a common rate into two private blue states and different return rates. This four-state chain is irreducible and is a factor of every equilibrium machine with its color law. $\square$

For the reference lamp of the foundations study, $m_1=m_2=1/3$, $(s_1,s_2)=(2,4)$, $k=1$ and $d(s)=s^2-12s+26$. Red rates $1,3,5$ with masses $1/12,1/2,1/12$ and neighboring flows $5/8,3/8$ give the same law.

**A diffusing copy.** The same lamp law also has a machine in which the red rate moves continuously. In red use a coordinate $x\in[-2,2]$ with total mass $2/3$ and density proportional to $\rho(x)=\sqrt{4-x^2}$. Enter blue at rate $3+x$. While red, let $x$ have generator

```math
 \frac1\rho\frac{d}{dx}\Big(\rho\,a\,\frac{d}{dx}\Big),\qquad a(x)=\tfrac14(4-x^2)(8-x). \qquad\text{(15)}
```

From blue, return at total rate $6$ with density proportional to $(3+x)\rho(x)$. The semicircle law has mean zero and variance one, matching the mean $3$ and variance $1$ of the red rate. Since $(\rho a)'/\rho=x^2-6x-1=d(3+x)$, the drift also matches. The flux $\rho a$ vanishes at both ends. Normalize the red stationary measure as $`d\pi_R=C\rho\,dx`$. Close $`\int a\,|u'|^2\,d\pi_R`$ from $C^1([-2,2])$. It is closable since a sequence tending to zero in $L^2(\pi_R)$ with derivatives Cauchy in $`L^2(a\,d\pi_R)`$ has limiting derivative zero on every compact interior interval, hence almost everywhere. Smooth contractions give the Markov property. This regular strongly local form gives a diffusion, conservative since the constant has zero energy. Integration by parts gives (15) on polynomials, without an endpoint term. Adding the bounded symmetric color jumps amounts to interlacing this diffusion with the given switching rates. Within red no jump of the hidden rate occurs. Hence this color law does not force the hidden rate to jump between values during red.

### 6.1. The exact range of a third moment

The same argument gives a description of **every distribution** of the red rate for the entire class in Theorem 5. It also gives endpoints for which neither a grid nor a limiting construction is needed.

**Proposition (rate distributions).** Write $p=m_1+m_2$. At a stationary time conditional on red, let $m$ and $m_2'$ be the mean and second moment of the reference rate, and write $v=m_2'-m^2>0$. Factor $d(t)=(t-a)(t-b)$ with $a< b$. The possible conditional distributions $\nu$ of the rate $R$ into blue, among all equilibrium machines with this record, are precisely

```math
 \mathrm{supp}\nu\subset[0,b],\qquad
 \int t\,d\nu=m,\qquad \int t^2\,d\nu=m_2'. \qquad\text{(16)}
```

Each is realizable by a bounded-rate jump machine. Its red state space can be the support of $\nu$ itself. The third moments fill exactly the interval

$$
 \boxed{\ \frac{(m_2')^2}{m}\ \le\ \mathbb E[R^3\mid\mathrm{red}]
          \ \le\ (a+b)m_2'-abm\ }. \qquad\text{(17)}
$$

Every value in this interval already occurs among irreducible **three-state** equilibrium chains with their stationary masses free to vary.

*Necessity.* If $k>0$, the signs in Section 6 give $s_1< a< s_2< b$ and $a>0$. If $k=0$ we have $a=s_1>0$, $b=s_2$. In either case $m_2'=(a+b)m-ab$ by zero total drift. Thus $v=(m-a)(b-m)$ and $a< m< b$.

Write $A,B$ for the red and blue events in the hidden space. Define $R=0$ on blue. In a general machine take $R$ to be the image under the prediction isometry of the reference function $(s_1,s_2,0)$. This is bounded since the reference prediction space is spanned by three bounded words. On red, $P_h1_B/h\to R$ as $h\downarrow0$ in $L^2$ by intertwining with the reference generator. Hence $R\ge0$, and it agrees with the usual total rate for a jump chain. Its first and second conditional moments are fixed by the isometry. The red part of the generator applied to $R$ is $\ell(R)$.

For any continuous nondecreasing $\psi$ on the bounded range, let $R_0,R_h$ be the values at two stationary times and $A_0,A_h$ their red events. Exchangeability gives

```math
 \frac1h\,\mathbb E[1_{A_0}1_{A_h}\psi(R_0)(R_h-R_0)]
 =-\frac1{2h}\,\mathbb E[1_{A_0}1_{A_h}
       (\psi(R_h)-\psi(R_0))(R_h-R_0)]\le0 .
```

Conditioning on the full initial state, the left side uses $(P_h R-R+R P_h1_B)/h$ on red, which tends to $\ell(R)+R^2=d(R)$. Consequently $`\int\psi(t)d(t)\,\nu(dt)\le0`$. With $\psi(t)=(t-b)_+$ this excludes any mass above $b$. Only two-time probabilities entered this step, so it applies to diffusions as well.

*Sufficiency.* Let $\nu$ satisfy (16). Write $d_+=\max(d,0)$, $d_-=\max(-d,0)$. Their integrals agree, with common value $D$. If $D>0$, put the following stationary flow from rates $x< a$ to rates $a< y< b$ and reflect it in the reverse direction:

```math
 C(dx,dy)=p\,\frac{d_+(x)d_-(y)}{D(y-x)}\,\nu(dx)\nu(dy). \qquad\text{(18)}
```

When $D=0$ use zero red flow. Dividing by the starting mass $`p\,\nu`$ gives a kernel with drift $d$ on either side of $a$. Its total rate is bounded by $b$, since $d_+(x)/(y-x)\le b-x$ and $d_-(y)/(y-x)\le b-y$ on these pairs. Give blue mass $1-p$ and join it to red by the symmetric flow $`p\,x\nu(dx)`$. These bounded rates define a conservative reversible process. The generator and letter masks act on $1_A,1_B,R$ exactly as in Section 6. In particular on blue the generator applied to $R$ equals $p m_2'/(1-p)$. This proves equality of every word probability. In this class the blue prediction vector is fixed, and on red the coordinate $R$ determines every prediction, so (16) describes the full set of one-time prediction laws.

*Sharpness.* The lower bound in (17) is Cauchy–Schwarz applied to $\sqrt R,R^{3/2}$ conditional on red. The upper one uses $\psi(t)=t$ above. For $m-a\le u\le m$ put conditional masses $v/(v+u^2),u^2/(v+u^2)$ at $m-u,m+v/u$, respectively. Both rates lie in $[0,b]$ and these laws satisfy (16). At $u=m-a$ the two rates are $a,b$ and $d=0$, giving the upper endpoint. At $u=m$ they are $0,m_2'/m$, giving equality in Cauchy–Schwarz. The third moment varies continuously. Both red states communicate with blue directly or through the other red state, even at rate zero by (18). This proves the assertion. The two endpoints also give another proof of non-forcing in Theorem 5. $\square$

**Reference lamp.** Here $m=3$, $m_2'=10$, $a=6-\sqrt{10}$ and $b=6+\sqrt{10}$. Formula (17) gives $[100/3,42]$. At the lower endpoint the conditional red masses are $1/10,9/10$ at rates $0,10/3$. The two rates inside red are $39/5,13/15$, respectively, and blue returns to the second red state at rate $6$. The upper endpoint is the [uncoupled form in the foundations study](../foundations/PROOF.md#durations-start-at-a-switch). These moments use a typical red time, not the start of a visit.

**Same predictions, different motion.** For the four-state copy above with red rates $1,3,5$, keep the same masses and all blue flows. Change the unordered red flows $(F_{12},F_{23},F_{13})$ from $(5/8,3/8,0)$ to $(3/8,1/8,1/8)$. The change at the first rate contributes $-2/4+4/8=0$ to its mass times drift, at the last it contributes the opposite, and at the middle the changes cancel. Thus the prediction law and even the observed law at all times agree. The total stationary mean jump rate is twice the sum of the unordered flows, including the blue flows of sum $2$. It changes from $6$ to $21/4$. Formula (18) constructs one motion for a law, without making the motion unique.

## 7. What each condition contributes

**A forced chain outside the one-sided test.** Put seven sites on a line with rate one across every edge in both directions. Read the letters

$$
 a,\ \mathrm{room},\ b,\ \mathrm{room},\ c,\ \mathrm{room},\ d .
$$

The stationary law is uniform and the seven predictions are independent. From a room site the total exit rate is two, there is no motion between room sites, and each of $a,b,c,d$ is one site. Conditioning on the first exit shows that every word prediction restricted to the room is a nonnegative combination of the four exit rates

$$
 a=(1,0,0),\quad b=(1,1,0),\quad c=(0,1,1),\quad d=(0,0,1).
$$

The middle value is at most the sum of its neighbors, so the middle indicator is not a limit of such combinations. Individual future distributions are distinct. The failure concerns isolation by nonnegative combinations. In any equilibrium machine let $a,b,c,d$ now denote the images of these functions. They are nonnegative with $a+c=b+d=1$ in the room. For the reference the products $ac,ad,bd$ vanish at all three room sites. The corresponding inner products in any machine vanish by (1). Equivalently they are the coefficients of $h^2$ in the probabilities of the three readings (probe, room, probe) at spacing $h$ for the pairs $(a,c),(a,d),(b,d)$. All three products are nonnegative and hence vanish almost surely. The probabilities at fixed positive spacing need not vanish. Hence all four are zero or one, and the only possibilities are

$$
 (a,b,c,d)=(1,1,0,0),\ (0,1,1,0),\ (0,0,1,1).
$$

These are the reference coordinates, including the four singleton probe blocks. The common support has seven points in dimension seven, so the Gram identity also fixes their masses. Theorem 4 forces the whole chain. In the coordinates $\theta_1,\theta_2,\theta_3$ of the sites in their order, $ac+ad+bd=\theta_1\theta_2+3\theta_1\theta_3+\theta_2\theta_3$. This is a two-sided test in the sense of Section 5.

**The monotone inequality does not follow from second moments.** Let a room have three states with symmetric rates $1$ between states $1,2$ and $2$ between states $2,3$. Each room state leaves at total rate two, to site $a$ at rates $3/2,1,1$ and to site $b$ at rates $1/2,1,1$. All five states have mass $1/5$ and all flows are symmetric. The predictions have dimension five. Replace the room functions by their images under

```math
 O_1=\frac17\begin{pmatrix}6&-2&3\\3&6&-2\\-2&3&6\end{pmatrix},\qquad
 O_2=\frac17\begin{pmatrix}6&3&-2\\-2&6&3\\3&-2&6\end{pmatrix}.
```

Both are orthogonal and fix constants. For every word the maximum of its three room predictions is at most three times the minimum. Condition on the first exit from the room. If it is before the last requested time, each exit destination contributes a nonnegative continuation probability times the exit-rate vector averaged by the internal motion, with common survival factor. Before exit all requested letters must be room. No exit contributes a constant. Both exit-rate vectors have the stated bound, which averaging and nonnegative addition preserve. Thus both turns keep all word predictions nonnegative, and both give five prediction vectors with $\int xx^*d\mu=I$. A law with five atoms determines the rates of its chain by Theorem 4's calculation. The room rates between pairs $12,13,23$ are

$$
 \tfrac1{49}(104,10,33)\ \text{ for }O_1,\qquad \tfrac1{49}(-6,65,88)\ \text{ for }O_2 .
$$

The first is another equilibrium machine with the same record. The second has a negative rate, so its law is outside $\mathcal M$. By Theorem 2 a monotone field detects it, although every one-sided positivity condition and every second moment agrees.

**An explicit separating field.** Use orthonormal state coordinates after the second turn, so the proposed atoms are $`\sqrt5\,e_i`$ with masses $1/5$ and $Q$ in these coordinates has $Q_{11}=-157/49$, $Q_{12}=-6/49$ and $Q_{22}=-180/49$. Set $w=e_1-32e_2$. The continuous monotone field $f(x)=(w\cdot x)_+ w$ tests just the first atom and gives

```math
 \int f(x)\cdot Qx\,d\mu=Q_{11}-32Q_{21}=5/7>0.
```

For an explicit polynomial use $`f(x)=\sqrt5\,(1+w\cdot x/(32\sqrt5))^{193} w`$. The odd power is increasing on the whole line. Since $Q1=0$ in these uniform-mass coordinates, the integral is $(5/7)((33/32)^{193}-1)-5754/49>0$. These witnesses exclude the proposed *law*. The record still has an equilibrium realization.

### 7.1. When predictions must move as a Markov chain

The finite reduction in [Petkov, Lemma D.2](https://hexagonmath.org/pdf/2611.00658v1#page=18) and the [finite-support part of the equilibrium test](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/equilibrium-test/proofs/tension.md) give a chain **on** the prediction points. Must the original process project to that chain? The issue is whether resolving a point into hidden substates could change its outgoing rates.

Fix $\mu=\sum_i p_i\delta_{x_i}\in\mathcal M$ with $n$ distinct points of positive mass. This implies $r\le n$ by (1). Consider the polytope

```math
 \mathcal C(\mu)=\left\{c_{ij}=c_{ji}\ge0,\ c_{ii}=0:
       \sum_{j\ne i}c_{ij}(x_j-x_i)=p_i Qx_i\quad\text{for all }i\right\}. \qquad\text{(19)}
```

Call $j$ a possible neighbor of $i$ if some feasible flow has $c_{ij}>0$. Let $N_i$ collect these indices. One can find them by maximizing each edge separately. The set is bounded, since taking the dot product with $x_i$ and summing gives $\sum_{i< j}c_{ij}|x_i-x_j|^2=-\mathrm{tr}Q$.

**Theorem 6 (finite support).** In every equilibrium realization with prediction distribution $\mu$, the prediction map is a Markov factor with the same transition law if and only if

```math
 \{x_j-x_i:j\in N_i\}\ \text{is linearly independent for each }i. \qquad\text{(20)}
```

If this holds, (19) has one solution and the factor rates are $c_{ij}/p_i$. If it fails, a reversible chain with $n+1$ states and the same $\mu$ has a prediction process that is not Markov even in stationarity.

Consequently, when $\mathcal M$ is nonempty, **some finite letter-preserving chain is a factor of every machine for the record** if and only if $\mathcal M$ consists of one finitely supported law satisfying (20). Existence of a finite realization alone does not suffice.

*Reduction and necessity of the flow equations.* Let $`A_i=\{z=x_i\}`$ and $b_j=1_{A_j}$. For $i\ne j$ let $c_{ij}(h)=h^{-1}\langle b_i,P_h b_j\rangle$. These are symmetric and nonnegative. Intertwining gives

$$
 \sum_{j\ne i}c_{ij}(h)(x_j-x_i)=p_i\frac{(e^{hQ}-I)x_i}{h}.
$$

The trace calculation with $(e^{hQ}-I)/h$ bounds all entries as $h\downarrow0$, so a subsequential limit satisfies (19). Conversely, each solution of (19) defines an equilibrium generator on the points, with rates $c_{ij}/p_i$. The map $v\mapsto(\langle x_i,v\rangle)_i$ intertwines generators by (19), respects the letters and is isometric by (3). Iterating through the word gives exactly $P$ and the specified prediction vectors.

*Sufficiency of the local test.* Each impossible edge has $c_{ij}(h)\to0$, since all subsequential limits lie in (19). On the full hidden space, for an initial state in $A_i$,

$$
 \sum_{j\ne i}\frac{P_h b_j}{h}(x_j-x_i)=\frac{(e^{hQ}-I)x_i}{h}.
$$

For impossible edges the nonnegative coefficients vanish in $L^1(A_i,\pi)$ because their integrals are $c_{ij}(h)$. For possible edges apply a fixed left inverse in (20). The coefficients converge in that same norm to the unique row $c_{ij}/p_i$. The diagonal follows from preservation of constants. This step recovers the rates given the **full** present, even if the hidden generator was never defined on the $b_i$ in $L^2$.

Write $Uu=\sum_i b_i u_i$ and $L$ for the finite generator just obtained. Then $`\|P_hU-Ue^{hL}\|_{\infty\to1}=o(h)`$ since there are only finitely many columns. For fixed $`t`$ telescope with $`h=t/k`$. The $`L^1(\pi)`$ contraction of $`P_h`$ and the supremum contraction of $`e^{hL}`$ bound $`\|P_tU-Ue^{tL}\|_{\infty\to1}`$ by $`k\,o(h)`$, which tends to zero. This proves the factor identity.

*Splitting one point.* If (20) fails at $i$, choose a nonzero relation $\sum_{j\in N_i}a_j(x_j-x_i)=0$. Average finitely many solutions of (19) to get $c$ positive on every possible edge. Split $i$ into $i^+,i^-$ of masses $p_i/2$, both with value $x_i$. Give each incident edge the two symmetric flows

$$
 c_{i^\pm j}=\tfrac12(c_{ij}\pm\eta a_j)
$$

for sufficiently small $\eta>0$, using $a_j=0$ off $N_i$. All other flows stay fixed and there is no edge between the copies. The same intertwining works, since the split rows have unchanged drift and their flows into every other row add back to $c_{ij}$. Their rates to a class with $a_j\ne0$ differ. Thus for small $t>0$ the two values of $P_t b_j$ on $A_i$ differ. Given $z_0=x_i$, the covariance of the events $z_{-t}=x_j$ and $z_t=x_j$ is the strictly positive conditional variance of $P_t b_j$ by reversibility. A stationary Markov prediction process would give zero.

*Why this covers every finite common factor.* A common finite factor determines all word predictions and hence fixes a single finite prediction law. If it has $n$ distinct prediction points the factor needs at least $n$ positive-mass states. The reduction in (19) is itself a realization with $n$ states, so a common factor can have at most $n$. It therefore coincides with the prediction partition up to renaming. The splitting argument rules it out if (20) fails. The other direction follows from sufficiency. When $n=r$ the points are independent, hence so are the displacements in every row, recovering Theorem 4. $\square$

**Finite decision given a support bound.** Suppose an argument from the record puts all admissible prediction points almost surely in a *known finite list* $Z\subset K$. This is stronger than a numerical bound on the size of one machine. One can decide the common-factor question using just linear programs and ranks with exact input. Impose (19), $p_i\ge0$, $\sum_i p_i=1$ and $\sum_i p_ix_ix_i^*=I$ on that list. The projection onto the mass vector is exact even when some masses vanish. At a zero-mass point $i$ with $d_i=\sum_j c_{ij}>0$, its position is the weighted average of its neighbors. Remove $i$ and add $c_{ji}c_{ik}/d_i$ to each remaining unordered pair $`\{j,k\}`$, $j\ne k$. Substitution preserves every remaining row. Isolated zero-mass points can be dropped. The surviving solution gives the claimed machine. This is the finite elimination of zero occupancy used in [the activity problem](../resource-tradeoffs/PROOF.md#4-the-least-mean-number-of-hidden-jumps).

Check feasibility, then minimize and maximize each mass. When every range collapses, remove all zero-mass points **before** maximizing edges and applying (20). In particular this is a terminating decision for a certified list with real algebraic coordinates and algebraic $Q$. It leaves open how to find such a list for a general input.

### 7.2. Two eight-point laws of rank seven

Here are two records to which that finite decision applies. Each forces one law on eight prediction points. Only one forces a finite chain.

Four room states $`(u,v)\in\{-1,1\}^2`$ show the same letter. Four probes $U_+,U_-,V_+,V_-$ each have a private letter. A room state is linked to $U_u$ and $V_v$ at rate one in both directions. Inside the room each sign separately flips at rate $\lambda$, for $\lambda=0$ or $1$. No further edges occur. The stationary measure is uniform. The word span consists of the four probe indicators and the three functions $1,u,v$ restricted to the room and zero elsewhere. Indeed, the room rates to the probes are $(1\pm u)/2,(1\pm v)/2$, obtained by differentiating one-step predictions. This seven-dimensional space is invariant under letters and the generator since the internal generator sends $u,v$ to $-2\lambda u,-2\lambda v$. In finite dimension invariance under the generator gives invariance under all waits.

In every equilibrium realization, the images of these rate functions are nonnegative by one-step limits. Hence both signs lie in $[-1,1]$ on the room. Their conditional second moments are one, and their means and mixed moment are zero by the Gram identity. Thus both take only the values $\pm1$ and the four joint masses conditional on the room are $1/4$. Each probe has just one prediction point because its word block has dimension one. All eight prediction points and their masses are fixed. The records for $\lambda=0$ and $1$ are different, since the compressed generator acts differently on the sign coordinates.

For $\lambda=0$, the probe rates fix every edge touching a probe. No room-to-room edge can occur in (19). In fact, the required internal drift is zero and the linear functional $(u',v')\mapsto uu'+vv'$ is strictly maximal at the starting corner. At each room point its two displacements to probes are independent by the separate probe coordinates. At a probe the two displacements have the same nonzero probe component and distinct room components, so they too are independent. Theorem 6 forces the complete eight-state chain.

For $\lambda=1$, one may instead flip both signs together at rate one, preserving exactly the two generator actions on $u,v$. Any mixture of the two **generators** works. All three other corners are therefore possible neighbors at a room point. The displacement to the opposite corner is the sum of the two displacements that flip only one sign. Condition (20) fails. To see the failure directly, average the two generators, split $(1,1)$ into two equal copies, and give them rates $(3/4,3/4,1/4)$ and $(1/4,1/4,3/4)$ to the two adjacent corners and the opposite corner, in that order. Reverse the split edges by detailed balance and keep the same exits to the probes. This is the nine-state witness from the proof. Its prediction process is not Markov. These two conclusions already follow from the probabilities of seven successive observations at any fixed positive spacing by the [grid lemma](../resource-tradeoffs/PROOF.md#2-what-a-finite-grid-supplies), with $r=7$ and five letters.

### 7.3. A switching sensor

[Dobrynin and Stroujkova, equations (1)–(4), (8)–(9)](https://arxiv.org/pdf/2611.24898v1#page=2) consider a binary sensor with positive rates $a,b,c,d$. In their order of the two alignments, the matrices for staying in one color and switching to the other are

```math
 T=\begin{pmatrix}-a-c&a\\ b&-b-d\end{pmatrix},\qquad
 M=\begin{pmatrix}0&c\\ d&0\end{pmatrix}.
```

The full generator has diagonal blocks $T$ and off-diagonal blocks $M$. Use their $S=a+b+c+d$, $s^2=cd$ and write $m=(ad+bc+2cd)/S$ for their $\mu$. They prove that for $m< s$ a four-state equilibrium model exists, with the same $S,s,m$ and hence the same entire observed law. We ask what a switch forces in **all** equilibrium realizations in this regime. The competing machines need not have the sensor's symmetry or graph.

**Proposition (switching rates).** Let $\alpha<\beta$ be the roots of

$$
 d_0(x)=x^2-Sx+Sm-s^2 .
$$

Conditional on the first color at a stationary time, the possible laws $\nu$ of the rate $R$ to the opposite color are precisely

```math
 \mathrm{supp}\nu\subset[s^2/\beta,\beta],\qquad
 \int x\,\nu(dx)=m,\qquad \int x^2\,\nu(dx)=s^2. \qquad\text{(21)}
```

The conditional law in the other color is the image of $(x^2/s^2)\nu(dx)$ under $x\mapsto s^2/x$. In every finite equilibrium realization, **each edge changing color joins states whose total rates to the opposite color multiply to $s^2$**. This uses the total cross-color rates at its two ends, even if an end has several such edges. The corresponding statement for an arbitrary machine is about the small-time flow defined below. No finite chain is a common letter-preserving factor, although four states are necessary and sufficient for an equilibrium realization.

*The observed coordinates.* Use the equilibrium model in the cited equation (9) as reference. In either color its rate column $r$ satisfies

$$
 T1=-r,\quad Tr=(Sm-s^2)1-Sr,\quad M1=r,\quad Mr=s^2 1 \qquad\text{(22)}
$$

where $T,M$ now use the equilibrium rates. Indeed $`M^2=cd\,I`$ and the determinant of $-T$ is $ad+bc+cd=Sm-s^2$. The colors have mass $1/2$ each. The conditional first two moments are $m,s^2$ by the stationary alignment probabilities and detailed balance. Since $m< s$, the two functions $1,r$ in each block are independent and lie in the prediction span by one-step differentiation. Its dimension is four. The isometry carries (22) into any equilibrium machine, and the rate $R$ there is the $L^2$ limit of the conditional opposite-color probability divided by time. It is bounded and nonnegative. As in Section 6.1, the drift inside either color is $d_0(R)$. Since $d_0(m)=m^2-s^2<0$ and $\alpha\beta=Sm-s^2=ad+bc+cd>s^2$, we have $0< s^2/\beta<\alpha< m<\beta$. The same increasing-function argument excludes rates above $\beta$ in either color.

*The switch constraint.* Let $\mu_R$ be the stationary rate law with both colors pooled. With $C_t$ the displayed color, form the finite measures

$$
 \kappa_h(dx,dy)=h^{-1}\Pr(R_0\in dx,R_h\in dy,C_0\ne C_h).
$$

They are symmetric. In the finite case their limit puts mass $\pi_i q_{ij}$ at $(R_i,R_j)$ for every oriented color-changing edge, adding repeated pairs. In general their masses stay bounded by (22). Every weak limit $\kappa$ as $h\downarrow0$ satisfies

```math
 \int \kappa(dx,dy)=x\,\mu_R(dx),\qquad
 \int y\,\kappa(dx,dy)=s^2\mu_R(dx), \qquad\text{(23)}
```

where both integrals are over $y$. Indeed the two opposite-color semigroup blocks, divided by $h$, act on $1,r$ in the limit as $M$ in (22), and one may multiply by any continuous test function of the initial rate. Since $y\le\beta$, (23) implies $x\ge s^2/\beta$ almost surely. By symmetry, (23) and the second moment,

```math
 \int \frac{(xy-s^2)^2}{y}\,d\kappa
 =s^2\int x^2\,d\mu_R-2s^2\int x^2\,d\mu_R+s^4=0.
```

Thus $xy=s^2$ almost everywhere. The first marginal now specifies the whole limit. Keeping just one orientation of the color change gives the same support, first marginal $x\nu(dx)/2$ and second marginal $y\nu_{\rm other}(dy)/2$ by detailed balance. This gives the stated change of measure. This limit uses endpoints at two nearby times and requires no sample-path assumption on the hidden process.

*Sufficiency and nonuniqueness.* Given (21), the transformed measure is a probability with the same first two moments and the same support bound, by substitution. Assign mass $1/2$ to each color. From rate $x$ switch at rate $x$ to the other color at rate coordinate $s^2/x$. The change of measure just derived balances these edges. In each color use (18) with its own conditional distribution, $p=1/2$ and drift $d_0$. All rates are bounded. The generator on the four functions now satisfies (22), so the observed law agrees at every set of times. In particular the rate and current color specify the entire prediction vector.

The two-point law on $`\{\alpha,\beta\}`$ with mean $m$ has second moment $s^2$ by the root equation. Its partner is on $`\{s^2/\beta,s^2/\alpha\}`$. Swapping the two conditional laws gives a different prediction law for the same record, since $s^2/\beta<\alpha$. Both constructions use just four states. Rank gives the lower bound, and distinct prediction laws rule out a common finite factor by Theorem 6. $\square$

**Five readings suffice.** At any spacing $\tau>0$ the reference operator preserves the two-dimensional space of functions that change sign under the exchange of color blocks. The difference of the color indicators is not an eigenvector of the generator because the two exit rates differ. It therefore cannot be an eigenvector at time $\tau$, by injectivity of the exponential on the real spectrum. Its image varies within both colors by antisymmetry. Thus the two indicators and the two masked one-step images span the four-dimensional prediction space. The [grid lemma](../resource-tradeoffs/PROOF.md#2-what-a-finite-grid-supplies) applies with depth one, so the exact joint law at five successive times already entails these conclusions in continuous-time equilibrium.

**Numerical instance.** Take $a=c=1$, $b=d=4$. This reference is itself reversible, with $S=10$, $m=8/5$ and $s^2=4$. In the first color put masses $9/13,4/13$ at $4/5,17/5$. In the second put masses $36/325,289/325$ at $5,20/17$. These are conditional masses. Formula (18) gives the internal flows. All switching rates differ from the original $1,4$, yet their paired products are still $4$.

### 7.4. Dissipation from three readings

Consider the other regime of the sensor, $m>s$. Can three snapshots, without the intervening switch times, exclude all equilibrium machines and give a positive lower bound on dissipation? Here is a bound for a general record and a sensor for which it works. Its two terms apply the overlap argument of [Dobrynin and Stroujkova, (S5.1)–(S5.6)](https://arxiv.org/pdf/2611.24898v1#page=16) separately to **different** and **equal** endpoint letters. We first determine what the two statistics alone cost in discrete time. We then use the result for continuous time and for independent experimental runs.

At times $0,\tau,2\tau$ write $A,B$ for the indicators that the letters at the ends of the first and second intervals differ, respectively. Any number of actual switches may occur between readings. Define

$$
 u=\Pr(A=1)=\Pr(B=1),\qquad v=\Pr(A=B=1),\qquad
 \delta=\sqrt{(u^2-v)_+}.
$$

Here $r_+=\max(r,0)$. Stationarity gives the equal marginals. The four probabilities of $(A,B)$ are $1-2u+v,u-v,u-v,v$, so $\delta\le\min(u,1-u)$. If the machine is in equilibrium, $A,B$ are conditionally independent with the same probability given the full middle state. Thus $v\ge u^2$ even on a general state space.

**Proposition (two statistics at a fixed spacing).** Among all stationary finite discrete-time Markov chains with deterministic letters, reversal fixing each state and specified $u,v$, the least entropy production per step in nats is

$$
 L(u,v)=2\delta\left(\mathrm{artanh}\frac{\delta}{u}
             +\mathrm{artanh}\frac{\delta}{1-u}\right).
 \qquad\text{(24)}
$$

The value is zero for $\delta=0$. For $\delta>0$ a ratio of one gives infinite cost. Four states suffice, with a binary display. This also solves the problem of matching an entire stationary binary triple invariant under interchange of the two colors. In that case each of the four probabilities above splits equally between the two choices of the middle color.

For a stationary finite continuous-time jump chain with the same statistics, the hidden entropy production rate $\sigma$ satisfies $\tau\sigma\ge L(u,v)\ge8\delta^2$. The first inequality is strict whenever $\delta>0$. For fixed $u,v$ with $0< L(u,v)<\infty$, the gap is bounded below uniformly even over arbitrarily many states and unbounded rates, as shown in (25) below.

*Lower bound.* Let $K$ denote the one-step kernel with stationary weights $\pi_i>0$, and $F_{ij}=\pi_i K_{ij}$. Per-step entropy production is $`D(F\|F^\top)`$, with natural logarithms. Partition all ordered pairs, including self-pairs, by whether their letters differ. In one class of pairs write $w$ for its probability and $z$ for the probability that both consecutive pairs belong to the class. Let $p_i,q_i$ be the conditional probabilities of the class going forward and backward given middle state $i$. The Markov property gives $z=\sum_i\pi_i p_iq_i$. With sums restricted to this class, Cauchy–Schwarz in each row and then over rows gives

$$
 \Omega=\sum_{ij}\sqrt{F_{ij}F_{ji}}\le\sum_i\pi_i\sqrt{p_iq_i}\le\sqrt z .
$$

Use $\Phi(t)=2\sqrt{1-t^2}\mathrm{artanh}\sqrt{1-t^2}$ on $0< t\le1$, with $\Phi(0)=+\infty$. It is strictly decreasing and strictly convex. For $r=\sqrt{1-t^2}$ its second derivative in the interior is $2(r/(1-r^2)-\mathrm{artanh}r)/r^3>0$, by integrating $1/(1-r^2)$. Give each ordered pair weight $(F_{ij}+F_{ji})/2$ and argument $2\sqrt{F_{ij}F_{ji}}/(F_{ij}+F_{ji})$, omitting zero weights. The weighted sum of $\Phi$ is the class contribution to $`D(F\|F^\top)`$ by symmetry of the class. The weights sum to $w$ and the weighted arguments sum to $\Omega$. Jensen gives at least $w\Phi(\Omega/w)$ when $w>0$. For $z< w^2$ this is at least $w\Phi(\sqrt z/w)$.

The two classes have $(w,z)=(u,v)$ and $(1-u,1-2u+v)$, both with $w^2-z=u^2-v$. Adding gives (24). For the numerical lower bound use $\mathrm{artanh}x\ge x$ and $1/u+1/(1-u)\ge4$.

*Attainment in discrete time.* When $\delta>0$, take a sign $Y$ for the displayed color and an auxiliary sign $H$, uniform on their four joint values. At each step replace $H$ by $-H$ and flip $Y$ with probability $u+H\delta$ using the old $H$. The law is stationary. Given the current state, the previous and next flip probabilities are $u-H\delta$ and $u+H\delta$. Thus the two-flip probability is $u^2-\delta^2=v$. The two classes each have constant overlap argument, and direct substitution gives (24), including the case of a missing reverse edge. When $v\ge u^2$ and $u>0$, choose a fixed flip probability $v/u$ with probability $u^2/v$, and zero otherwise. Keep this hidden choice forever and start the displayed sign uniformly. Each component is reversible, and the first two moments of the flip probability are $u,v$. When $u=0$ use a constant sign chosen uniformly. These constructions all have color-exchange symmetry.

*Continuous time.* Take $K=\exp(\tau Q)$ for the hidden generator. Projecting a stationary path and its reversal on $[0,\tau]$ to their two endpoints gives $`D(F\|F^\top)\le\tau\sigma`$ by data processing. Every diagonal pair has positive weight, since the probability of making no jump from state $i$ over the interval is $e^{\tau Q_{ii}}>0$. Its overlap argument is one. For $\delta>0$ the equal-letter class has mean argument strictly below one. Strict convexity makes the Jensen inequality in this class strict for finite cost. The one-step cost is finite even for a chain of infinite path cost, since within each closed communicating class all entries of $K$ are positive. This also excludes infinite $L$ here. $\square$

*Why a midpoint costs more.* The preceding strictness uses the probability of no jumps. That probability may itself tend to zero as the rates grow. We give a positive gap independent of all state counts and rates. Write $w=1-u$ for the equal-letter probability and assume $0<\delta<\min(u,w)$. Set

$$
 b=\sqrt{1-\delta^2/w^2},\qquad
 \lambda=\frac{\pi}{\mathrm{artanh}(\delta/w)},\qquad
 C=1+\lambda+\lambda^2 .
$$

Here $\pi$ in the numerator denotes the circle constant. Then

$$
 \boxed{\quad\tau\sigma\ \ge\ L(u,v)+\frac{2w b^2}{3 C^2}\quad}. \qquad\text{(25)}
$$

To prove it consider **one** sampling interval, with an unobserved midpoint. Write $H=\exp(\tau Q/2)$, $`H^*_{ji}=\pi_i H_{ij}/\pi_j`$ for its stationary reverse, and

$$
 D_{ijk}=\pi_i H_{ij}H_{jk},\qquad
 D^-_{ijk}=D_{kji},\qquad
 \rho=(D+D^-)/2,\qquad Z=\frac{2\sqrt{D D^-}}{D+D^-}
$$

entrywise on positive mass. The two laws have the same support. The entropy of $D$ relative to $D^-$ is $\mathbb E_\rho\Phi(Z)$ and is at most $\tau\sigma$ by projection of paths. For either endpoint class, summing $\sqrt{D D^-}$ over the middle index gives at most $\sqrt{F_{ik}F_{ki}}$ by Cauchy–Schwarz. Thus the earlier class bounds hold with $Z$ in place of the one-step overlap argument. In particular $\mathbb E_\rho[Z\mid E]\le b$, where $E$ denotes equal endpoint letters.

One more constraint holds under this conditioning. Define $g(t)=t\cos(\lambda\mathrm{arcosh}(1/t))$ for $0< t\le1$, $g(0)=0$. Since $\mathrm{arcosh}(1/Z)=|\log(D/D^-)|/2$,

```math
 w\mathbb E_\rho[g(Z)\mid E]
  =\sum_j\pi_j\sum_{\text{letters }a}
     \left|\sum_{i:\,\mathrm{letter}(i)=a}
       \sqrt{H_{ji}H^*_{ji}}\,
       \exp\!\left(\frac{\mathrm i\lambda}{2}
                         \log\frac{H_{ji}}{H^*_{ji}}\right)\right|^2
  \ge0 . \qquad\text{(26)}
```

Zero-weight summands are omitted. Indeed $`D_{ijk}=\pi_jH^*_{ji}H_{jk}`$, so its log ratio to the reverse is the difference of the two half-step log ratios out of $j$. Requiring both ends in the same letter makes the double sum an absolute square. In the four-state optimum with $\delta>0$ and finite cost, the overlap argument is constant at $b$ on equal letters, so the corresponding one-step sum is negative.

Since $\mathrm{arcosh}(1/b)=\mathrm{artanh}(\delta/w)$, we have $g(b)=-b$. The function $g$ is $C$-Lipschitz. With $y=\mathrm{arcosh}(1/t)>0$ the derivative is $\cos(\lambda y)+\lambda\sin(\lambda y)\coth y$. Use $\coth y\le1+1/y$ and $|\sin(\lambda y)|\le\min(1,\lambda y)$. Equation (26) and Cauchy–Schwarz now give

$$
 \mathbb E_\rho[(Z-b)^2\mid E]\ \ge\ b^2/C^2 .
$$

Finally $\Phi''\ge4/3$ by the series for $\mathrm{artanh}$ in the second derivative above. Expand about $b$. The linear term has nonnegative conditional expectation because $\Phi'(b)<0$ and $\mathbb E_\rho[Z\mid E]\le b$. The quadratic term contributes at least $2b^2/(3C^2)$ beyond $\Phi(b)$. Multiply by $w$ and use the original bound for the other class to obtain (25). The proof only needs a stationary Markov midpoint with two equal half-steps and an entropy budget for their joint law. $\square$

For the sensor with $m>s$, expanding the two off-diagonal semigroup blocks at zero yields $u=m\tau+O(\tau^2)$ and $v=s^2\tau^2+O(\tau^3)$ by $M^2=s^2 I$. Then $L/\tau$ tends to $2\sqrt{m^2-s^2}\mathrm{artanh}(\sqrt{m^2-s^2}/m)$, their equation (7) in nats. The equal-letter term vanishes in this limit. At a fixed spacing it contributes even though the jumps between readings are unavailable.

**A finite experiment.** Use the score $W=(2-6A)(2-6B)$, fixed in advance. Its value is $4$ when both endpoint comparisons show equal colors, $-8$ for exactly one and $16$ for two. In particular

$$
 \mathbb EW=36\big((u-1/3)^2+v-u^2\big),\qquad
 \sigma\ \ge\ \frac{2}{9\tau}(-\mathbb EW)_+ . \qquad\text{(27)}
$$

The second inequality follows from $\tau\sigma\ge8\delta^2$. For $N$ independent triples, each started in stationarity from the same machine, let $\bar W$ be the sample average. A lower confidence bound for $\sigma$ at level $1-\alpha$, $0<\alpha<1$, is

$$
 \frac{2}{9\tau}\left(-\bar W-
       24\sqrt{\frac{\log(1/\alpha)}{2N}}\right)_+ . \qquad\text{(28)}
$$

Indeed [Hoeffding's inequality, Theorem 2](https://doi.org/10.1080/01621459.1963.10500830) bounds the probability of either specified one-sided deviation of size $b>0$ by $\exp(-2Nb^2/24^2)$. Here the dangerous tail for coverage is $\bar W\le\mathbb EW-b$. A cut of one long trajectory into triples need not supply independent starts.

Take the sensor of Section 7.3 with $a=d=19$, $b=c=1$, so $m=10$ and $s^2=19$. Display the two signs $Y=\pm1$ at spacing $\tau=1/25$. On antisymmetric functions the generator has matrix

```math
 T-M=\begin{pmatrix}-20&18\\-18&-20\end{pmatrix}.
```

The two alignments have equal stationary probabilities. Exponentiation gives $C(t)=\mathbb E(Y_0Y_t)=e^{-20t}\cos(18t)$. Since $1-2A=Y_0Y_\tau$ and $1-2B=Y_\tau Y_{2\tau}$,

$$
 \mathbb EW=1-6C(\tau)+9C(2\tau)<-3/4 .
$$

For the strict inequality use $C(\tau)>1/3$ and $0< C(2\tau)<1/36$. Both follow by bounding the exponential and cosine series between their partial sums with ten and eleven terms, where the tails alternate with decreasing magnitudes. Each of the two pair laws taken separately can be matched by a symmetric reversible two-state chain at that lag, by choosing flip rate $-\log C(t)/(2t)$. The score uses both lags. The identity in (27) needs only stationarity. For any binary record, the two pair correlations suffice to calculate the mean score.

Any equilibrium triple law at this spacing differs from the sensor triple by more than $1/32$ in total variation, since $\mathbb EW\ge0$ in equilibrium and the score range has length $24$. Every finite jump machine producing that triple has $\sigma>25/6$ by (27). Take $N=8192$ and reject equilibrium when $\bar W<-3/8$. Under **any** equilibrium machine the probability of rejection is at most $e^{-4}$. Under this sensor the probability of failing to reject is at most $e^{-4}$, by the other tail with the same $b=3/8$. The sum is less than $1/20$. Formula (28) at $\alpha=e^{-4}$ is positive exactly on rejection. This is a sufficient sample size for this comparison. The same rule can have low power at other rates or spacings.

## 8. Relation to prior work

### What the quantifier over machines means

In [Kline and Tamer, Section 2.1](https://tamer.scholars.harvard.edu/sites/g/files/omnuum7756/files/tamer/files/klinetamer-are-aug2022.pdf#page=5) the parameters that generate one observable distribution form an observational equivalence class. Here the parameter is a reversible generator or semigroup with its stationary law and letter map. Its image under the prediction-law map is $\mathcal M(P)$. In the terminology of [sharp identification](https://tamer.scholars.harvard.edu/sites/g/files/omnuum7756/files/tamer/files/klinetamer-are-aug2022.pdf#page=9), (17) is sharp because every point is attained. The logic of asking for a common property is also [data informativity, van Waarde et al., Problem 1](https://arxiv.org/pdf/1908.00468#page=3). Their inclusion of all data-consistent systems in a property class becomes inclusion of all equilibrium realizations in the class admitting a specified factor. Here the input consists of exact probabilities and the state space can vary. The work is in deriving the constraints, constructing machines from them and deciding the inclusion.

[Heller's discrete-time realization criterion](https://doi.org/10.1214/aoms/1177700000), in the corrected formulation of [Boyle and Petersen, Theorem 4.38](https://petersen.web.unc.edu/wp-content/uploads/sites/17054/2018/04/06Jan2010.pdf#page=38), requires a strongly convex polyhedral cone preserved by the word operators, containing the initial vector and nonnegative under the terminal functional. It concerns existence of a finite Markov source. [Arveson, Theorem 2.3.13](https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-arveson/1980s/1986_Markov_operators_and_OS-positive_processes.pdf#page=60) gives reflection-positive records without a symmetric Markov extension in **discrete time**. A continuous-time example to which Theorem 1 applies directly is [Petkov, Corollary 3.4](https://hexagonmath.org/pdf/2611.00658v1#page=4). For that six-letter record $\mathcal M(P)$ is empty.

### How much follows from the equilibrium test

Terra Incognita's [tree criterion](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/equilibrium-test/proofs/trees.md) gives a sequence of finite outer tests for the **existence** of a continuous-time equilibrium machine. Its [monotone-field criterion](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/equilibrium-test/proofs/tension.md) already gives (3) under an existential quantifier and the infeasibility certificate in Theorem 3. In its notation put $h=e$, $H=Q$ and use the basis defining $K$. Its polynomials are monotone on a containing ball. Those tests alone suffice even for **prescribed** $\mu$, as follows.

The approximation step in that proof gives bounded symmetric jump generators $L_j$ on $(K,\mu)$ such that $`\|L_j J-JQ\|\to0`$, $Jv(x)=x\cdot v$. Differentiating $e^{(t-u)L_j}Je^{uQ}$ gives $`\|e^{tL_j}J-Je^{tQ}\|\le t\|L_jJ-JQ\|`$. For each rational $t>0$ take a weak limit of the stationary two-point distributions on $K^2$. It is exchangeable with marginal $\mu$ and conditional mean $e^{tQ}x$ by testing the last estimate against continuous functions. The word map $x\mapsto(\langle x,g_w\rangle)_w$ takes values in $[0,1]^W$ almost surely. Indeed the associated word probabilities for $L_j$ converge in $L^2(\mu)$ to those coordinates by telescoping, since the masks intertwine exactly. Pushing the pair forward now gives (2) and the moment identity for the chosen law. Theorem 1 applies. Thus Theorem 2 also follows by retaining the two-point marginals in the earlier approximation. Section 3 gives a different construction directly from the measure on displacements. Formula (4) optimizes nonzero objectives. Its minimax step is standard convex duality.

There is a second way to see the relation for Theorem 1. From the kernels $G_h$ in (6) form the bounded jump generators $(G_h-I)/h$. At each fixed $t$ their semigroups act on $Jg_w$ as $J\exp(t(B(h)-I)/h)g_w$, tending in norm to $JB(t)g_w$ by spectral calculus. Thus all finite lists of conditional word probabilities converge jointly in law under the same $\mu$. In the compactness argument of the tree criterion one can retain all the coordinates formed by products and rational waits, including those words. The limiting machine has the prescribed one-time prediction law. The form proof in Section 2 additionally constructs the semigroup on the prediction space itself.

[Cavalletti and Westdickenberg, Theorem 2.1](https://arxiv.org/pdf/1305.2692#page=4) represent functionals nonnegative on monotone maps on Euclidean space using positive semidefinite matrix measures. Equation (10) also keeps displacements between separated letter blocks. Its diagonal part records limiting directions. The relaxation (11) preserves the required coordinate drift even when the representing measure charges points of zero stationary mass.

Dirichlet forms on images of a space under finitely many functions are classical, as in Bouleau and Hirsch, *Dirichlet Forms and Analysis on Wiener Space* (1991). Compactness of $\Gamma$-limits and their quadratic structure are in Dal Maso, *An Introduction to Γ-Convergence* (1993), Chapters 8 and 11. The correspondence between Dirichlet forms and symmetric Markov semigroups is in Fukushima, Oshima and Takeda, *Dirichlet Forms and Symmetric Markov Processes* (2011), Chapter 1. The certificates use [Putinar's theorem](https://doi.org/10.1512/iumj.1993.42.42045).

[Petkov, Theorem 3.1](https://hexagonmath.org/pdf/2611.00658v1#page=3) constructs an equilibrium realization of minimum size when the rank is at most the number of letters plus one, and [Chen, Theorem 2](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md) relates its existence to vanishing cost when every letter block has dimension at most two. [Kuang](https://github.com/fykuang02/PC-90064/blob/e83ee16f0572f6a0c8faa8e602e8c9d3884b89c5/README.md) constructs larger ones under a factorization condition. [Aznagulov](https://arxiv.org/abs/2609.14623) characterizes equilibrium realizability with a bounded state count by vanishing entropy cost. These results ask for one machine, or its cost. The three-state records of Theorem 5 have rank three, two letters and block dimensions two and one. They have a minimum-size equilibrium machine, and it is never a factor of all the others.

### Existence, factors and switching rates

[Marin and Rossi, Definition 1 and Proposition 1](https://www.dais.unive.it/~srossi/Papers/acta16.pdf#page=8) give the usual strong lumpability test for a specified generator and partition. Rates into each other part must be constant throughout a part. In (19) one has only **mean** rates across parts. Theorem 6 determines when these force the full conditional rates in every realization, including refinements with more states. The proof also constructs a refinement when they do not.

The [three-state parametrization of Siekmann, equations (52)–(61)](https://arxiv.org/pdf/2510.26728v1#page=21) includes a detailed-balance form with one red exit rate zero. In the reference lamp his $S=20$ and open exit rate $6$ give the other rate $20/6$. The [uncoupled representation of Bruno, Yang and Pearson](https://doi.org/10.1073/pnas.0409110102) gives the other endpoint as in the [foundations calculation](../foundations/PROOF.md#durations-start-at-a-switch). When two inequivalent three-state equilibrium representations exist, non-forcing at three states is already immediate by bijectivity. Section 6 gives a four-state alternative throughout this class. Section 6.1 characterizes all conditional rate distributions even for nonfinite machines.

In [Dobrynin and Stroujkova, equations (5) and (9)](https://arxiv.org/pdf/2611.24898v1#page=4), the sign of $s^2-m^2$ separates the regimes and a four-rate parametrization supplies one equilibrium model for $m< s$. The product $cd$ is explicit in that parametrization. Section 7.3 derives the product edge by edge for arbitrary equilibrium graphs, and obtains all rate laws and their cross-color flow. The case $m>s$ has no equilibrium realization here either, since the reflected moment identity would imply a negative variance. At $m=s$ their telegraph law has a two-state factor by Theorem 4.

### Dissipation at finite spacing

The flux overlap and convex function used in (24) are those of [Dobrynin and Stroujkova, (S5.3)–(S5.6)](https://arxiv.org/pdf/2611.24898v1#page=16). The substitution is $F_{ij}=\pi_i K_{ij}$ at one sampling interval, with $(\mu,s)$ replaced first by $(u,\sqrt v)$ and then by $(1-u,\sqrt{1-2u+v})$. Keeping the diagonal in the second group yields strictness for each continuous-time chain. Conditioning the geometric mean of forward and reversed paths on an equal-letter pair then gives the uniform gap through the sum of squares (26). The alternating auxiliary sign shows why the two bounds can be attained together in discrete time. [Raux, Maier and Seifert](https://arxiv.org/abs/2608.03619) use the asymmetry of two-time correlations at finite lag. For the binary record here every pair law is symmetric by stationarity. It is the relation between two lags that gives (27).

[Jiang](https://doi.org/10.5281/zenodo.25311349) and [Cao and Xiao](https://doi.org/10.5281/zenodo.25332687) study confidence bounds and the limits of inference with a fixed number of independent starts as records grow long. Equation (28) keeps the record length at three, varies the number of independent starts and uses an explicit bounded score. It uses ordinary bounded-variable concentration and gives no optimality statement about power.

## 9. Scope and open cases

Theorems 2–5 assume a finite prediction dimension. Theorem 6 assumes finite support, which implies finite prediction dimension. Theorem 1 covers infinite dimension through pairs at short times. Reversal leaves hidden states in place throughout. The prediction-law results concern equilibrium realizations. Section 7.4 also treats dissipative finite chains using the entropy of the hidden law relative to its reversal. If reversal may exchange states, (1) becomes an indefinite pairing, and the [six-state example](../foundations/PROOF.md#if-reversal-may-exchange-states) changes even the second moment of a prediction. The certificates in (5) may need unbounded degree as $\varepsilon\to0$. The finite decision in Section 7.1 requires a certified list of possible points. For the two frequencies in Section 7.4 the optimum is exact in discrete time. Bound (25) separates the continuous-time infimum from that optimum when it is positive and finite. It does not evaluate the continuous-time infimum. Without such a list no general finite procedure is given here for deciding from rational data whether $\mathcal M$ is a single law. For two letters, consider irreducible chains whose states have independent predictions. A two-state chain is its own record and is forced trivially, no three-state chain is forced, and some four-state chain is. The corresponding sizes for more letters are not determined here.

The finite examples can be reproduced by [the accompanying calculation](check.py). It uses rational arithmetic for the flows, the generator actions on the prediction spaces and the polynomial separating field. The endpoint with irrational rates uses the identity $t^2=12t-26$ at both roots. The continuous-state and universal statements rely on the proofs above.
