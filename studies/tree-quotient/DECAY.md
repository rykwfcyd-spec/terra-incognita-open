# An integer ratio when only finitely many distinct directions remain ambiguous

[Divergence symmetry](RECIPROCITY.md) · [Earlier result under a posterior gap](CHARGES.md)

## 1. The condition

Let $`\mu`$ be symmetric, finitely supported and generating, with full Poisson boundary $`(B,\nu)`$. Suppose the generator densities take just the values $`q,1/q`$ with $`q>1`$. Write $`\nu_x=x_*\nu`$,
```math
            p=1/(1+q),\quad u=1-2p,\quad
       A_{(x,xs)}=\{d\nu_{xs}/d\nu_x=q\},\quad f_A(z)=\nu_z(A).
```
Identify events equal almost everywhere. In the following condition count **distinct events**, over edges of the entire group.

**Finite ambiguity.** For every $`\epsilon>0`$ only finitely many $`A`$ have
```math
                         \epsilon\le f_A(1)\le1-\epsilon.\qquad\text{(1)}
```
This holds at one vertex exactly when it holds at all vertices, by translation. Equivalently for every supported $`s`$, $`f_{A_{(1,s)}}(z)(1-f_{A_{(1,s)}}(z))`$ tends to zero off finite sets on $`H_{A_{(1,s)}}\backslash G`$, where $`H_A`$ is the stabilizer of $`A`$. Indeed the distinct translates of one event are indexed by these cosets with the translating element inverted.

**Theorem.** Under finite ambiguity, $`q`$ is an integer. We allow arbitrary intermediate values in (1), including values strictly between $`p`$ and $`1-p`$. In particular, a nonintegral equality case would require infinitely many different events of probabilities bounded away from both zero and one.

The [posterior gap proof](CHARGES.md) used a decision that could change only at an edge with the very same event. We will allow each decision to change on other edges. The main issue is to control the stabilizers even when they are infinite.

## 2. Working in one class

Write $`D(x,y)=D(\nu_x\Vert\nu_y)/\log q`$, symmetric by [reciprocity](RECIPROCITY.md). Directly,
```math
                 D(x,zs)-D(x,z)=1-2 f_{A_{(z,zs)}}(x).\qquad\text{(2)}
```
The response $`R(A,E)`$ of one event to the edge of the other is symmetric and depends only on the two events, by [the mixed difference formula](RECIPROCITY.md#3-a-forced-equality-in-cauchyschwarz). Its value times $`u`$ is the increase in probability. If $`R(A,E)\ne0`$, the $`H_A`$-orbit of $`E`$ is finite. Every member has the same fixed nonzero response across a fixed edge of $`A`$, so its probability at the start of that edge is bounded away from both zero and one, by the two bounded likelihood ratios. Use (1). Reversing the roles of the events proves that $`H_A`$ and $`H_E`$ are commensurable.

Separate events by commensurability of their stabilizers. At every vertex the weighted sum of the high indicators is $`p`$ almost surely. The sums of the centered indicators within each class are pairwise orthogonal in the native law at that vertex by the covariance formula for $`R`$. Hence in **each class** the weighted sum of the high indicators equals $`p`$ times the total weight of that class there. This identity holds under every translated law by equivalence.

Keep one class, and a connected component $`U`$ of its edges containing at least one edge. Write $`P`$ for the walk retaining those steps and holding otherwise. Then $`P`$ is symmetric and all $`f_A`$ are harmonic on $`U`$ by separate balance. Write $`a=\min_{s\in S}\mu(s)>0`$, where $`S`$ is the support. Every vertex of $`U`$ has retained mass at least $`a`$. Use $`\mathcal A`$ for the events of the retained oriented edges of $`U`$, including their complements. Let $`L`$ be the left translations preserving the class and the component, and $`J_A=H_A\cap L`$.

The action of $`L`$ has finitely many edge and vertex orbits. Two retained edges of the same label in $`U`$ are carried to each other by the left translation of their starting points, which necessarily preserves the class and then the component. In particular $`\mathcal A`$ has finitely many orbits. The $`J_A`$ are pairwise commensurable, and each has finite orbits on individual events in $`\mathcal A`$. The edges for each specified event and label form at most one $`J_A`$-orbit. Also $`J_A\backslash U`$ injects into $`H_A\backslash G`$, since an element of $`H_A`$ moving a vertex of $`U`$ within $`U`$ preserves the class and component.

## 3. Uniform escape in the quotients

For all $`A\in\mathcal A`$ there is a common $`r<1`$ bounding the operator norm of $`P`$ on $`\ell^2(J_A\backslash U)`$ with counting measure. Here are details since no posterior gap is assumed.

Take a typical direction and the negative of the height $`\log_q(d\nu_z/d\nu)`$ as a function of $`z\in U`$. Edge increments are signs with drift at least $`au`$ by separate balance. Average these increments over $`J_A`$, using the finite orbit of each tuple of events for every finite list of edges. The uniform averages are consistent since equivariant maps of finite transitive sets have equal-size fibers. The result is invariant under $`J_A`$, is bounded by one and sums to zero on closed paths.

The integrated function on $`U`$ descends to $`J_A\backslash U`$. Indeed under $`j\in J_A`$ it changes by a constant. A path from $`o`$ to $`jo`$ and all its translates by $`J_A`$ together use only finitely many events. The likelihood ratio along **any** concatenation of these paths is constant on the atoms of that finite partition. A positive-mass atom at the starting point bounds the ratio there from above by its reciprocal mass. In averaging the exponent from $`o`$ to $`j^n o`$, the translated paths start at $`h o`$ for $`h\in J_A`$. The finite partition is $`J_A`$-invariant up to permutation, so the minimum positive atom mass is the same for all those starting laws. The uniform **upper** bound on the averaged exponent for both positive and negative $`n`$ forces the additive constant to vanish.

Thus a function $`b`$ on the quotient has increments bounded by one and $`(P-I)b\ge au`$. For finitely supported real $`w`$, summation by parts gives
```math
       au\|w\|_2^2\le\langle(P-I)b,w^2\rangle
                          \le\sqrt2\,\|dw\|_2\|w\|_2 ,
\qquad
       \|dw\|_2^2=\tfrac12\sum_{z,s}\mu(s)|w(zs)-w(z)|^2,
```
using retained steps only. The quotient transition is symmetric by edge reversal. The upper spectral bound $`1-(au)^2/2`$ is a norm bound as well, by nonnegative entries.

On this quotient $`f_A`$ tends to zero or one off finite sets by (1). Round to $`\sigma_A(z)=\mathbf1_{\{f_A(z)>1/2\}}`$. Its gradient has finite support because a change of side requires both endpoints to have probabilities bounded away from zero and one by the edge ratios. Consequently
```math
                    f_A-\sigma_A\in\ell^2(J_A\backslash U).\qquad\text{(3)}
```
Indeed $`(I-P)(f_A-\sigma_A)`$ has finite support. Invert $`I-P`$ in $`\ell^2`$ using the bound just proved. The difference between this solution and $`f_A-\sigma_A`$ is harmonic and vanishes at infinity, hence zero by the maximum principle. The quotient is infinite by the norm bound.

For every $`x\in U`$ it follows that
```math
                    \sum_{E\in\mathcal A}|f_E(x)-\sigma_E(x)|^2
                           <\infty.\qquad\text{(4)}
```
Use (3) for a finite list of representatives $`A`$. Distinct events $`gA`$ with $`g\in L`$ give distinct $`J_A`$-orbits of $`g^{-1}x`$ by freeness of left translation on vertices. This proves (4).

## 4. A stabilizer sees only finitely many laws

Fix $`A\in\mathcal A`$ and $`o\in U`$. We prove that $`\{\nu_x:x\in J_A o\}`$ is finite. Choose a finite $`J_A`$-invariant set $`\mathcal F`$ of events, closed under complementation, so that the sum in (4) outside $`\mathcal F`$ is as small as desired, **uniformly for $`x\in J_A o`$**. This is possible by taking the $`J_A`$-orbits of a finite exceptional set at $`o`$. Each vector of values $`(f_E(x))_{E\in\mathcal F}`$ is a permutation of a fixed finite list.

Take $`x,y\in J_A o`$ with all those values equal. For $`E\in\mathcal A`$ put
```math
            r_E=\sigma_E(y)-\sigma_E(x),\qquad
            t_E=f_E(y)-f_E(x).
```
Both vanish on $`\mathcal F`$. Outside it no ties occur and $`|t_E-r_E|`$ is uniformly as small as desired. In particular $`r_{E^c}=-r_E`$. Separate balance gives zero weighted sum of $`t_E`$ on the outgoing retained edges of any vertex. As weighted sums of the $`r_E`$ take values in a fixed finite set, they too are exactly zero once $`\mathcal F`$ is large enough.

Only finitely many $`r_E`$ are nonzero. Indeed for fixed $`x,y`$ the density ratios of $`\nu_x,\nu_y`$ are bounded in both directions, so a different side forces a probability bounded away from zero and one at $`x`$. Use (1).

Consider the bounded harmonic function
```math
       \phi(z)=D(x,z)-D(y,z)
                  =\int\log_q(d\nu_y/d\nu_x)\,d\nu_z .
```
On an edge with event $`E`$ its gradient is $`2t_E`$ by (2). Take the common intersection $`J`$ of the $`J_E`$ for the finitely many different sides and the events of one path in $`U`$ from $`x`$ to $`y`$, adding $`J_A`$ as well. Then $`\phi`$ descends to $`J\backslash U`$ since the integrand is a sum of signs of those path events. The edge field $`r_E`$ descends too and has finite support there by commensurability. Pairing this divergence-free field against the gradient of $`\phi`$ gives zero by summation by parts on the quotient. Every nonzero summand would be strictly positive since $`r_E t_E>0`$ on a change of side. This proves $`r_E=0`$ everywhere.

We now have $`\sum_E t_E^2`$ uniformly arbitrarily small by (4) outside $`\mathcal F`$ and exact equality on $`\mathcal F`$. Here and below one fixes a sufficiently large finite $`\mathcal F`$ before selecting $`x,y`$. To pass from small differences to equality, run $`P`$ from any $`z\in U`$. For any fixed $`E`$, at time $`n`$ the probability of taking an edge of event $`E`$ is at most $`r^n`$. Indeed for each label its possible starting points form at most one orbit on $`J_E\backslash U`$, whose probability is at most $`r^n`$ by the norm bound. Sum with the step weights. The martingale $`\phi(X_n)`$ therefore satisfies
```math
          \mathrm{Var}_z\phi(X_\infty)
                        \le\frac4{1-r}\sum_{E\in\mathcal A}t_E^2.\qquad\text{(5)}
```
Here $`\phi(X_\infty)`$ denotes its limit. That limit is integer-valued. The integrand defining $`\phi`$ is a sum of finitely many signs from the path. Each corresponding probability martingale tends to zero or one by escape on its quotient and (1). Escape follows by summing the geometric bound for every finite set.

Make (5) less than $`1/100`$ uniformly, with every $`2|t_E|<1/4`$. Each $`\phi(z)`$ is within $`1/10`$ of an integer, and adjacent vertices must use the same integer. Since $`U`$ is connected and the martingale limit is integer-valued, the limit must equal this one integer everywhere. Hence $`\phi`$ is constant. Evaluating at $`x,y`$ gives $`D(x,y)=0`$, proving $`\nu_x=\nu_y`$ and the finiteness claim.

## 5. A graph of measures and its distance

Identify vertices of $`U`$ with equal laws, keeping adjacency whenever an edge exists between representatives. Call the resulting connected graph $`Y`$ and its distance $`d`$. The action of $`L`$ still has finitely many edge and vertex orbits. The graph is locally finite: every possible outgoing event at a vertex has probability $`p`$ there, so only finitely many such events are possible by (1). Each determines the next law. Every edge has a well-defined event and changes the side for that event since the two probabilities are $`p,1-p`$.

For each $`E\in\mathcal A`$ let $`C_E`$ consist of all endpoints of edges where $`\sigma_E`$ changes, **including changes across edges of other events**. It is finite. The corresponding changes on $`U`$ have endpoints in finitely many $`J_E`$-orbits by Section 3. Each orbit has only finitely many laws by Section 4. By equivariance and finitely many event orbits there is a common bound $`D_0`$ on the diameters of these sets. There is also a common bound on the number of $`J_E`$-orbits in $`U`$ of endpoints of actual changes there.

For constants independent of $`E`$ and $`x\in Y`$ we have
```math
             |f_E(x)-\sigma_E(x)|\le C r^{d(x,C_E)}.\qquad\text{(6)}
```
Start the walk on $`U`$ from a representative. Its probability martingale converges to a bit of mean $`f_E(x)`$ as in Section 4. If this bit differs from the initial side, the path must encounter one of the finitely many orbits of a change. This takes at least the indicated distance in $`Y`$. Sum the geometric bound of Section 3 from that time on.

**Distance comparison.** There is a constant $`C_1`$ with
```math
                      d(x,z)-C_1\le D(x,z)\le d(x,z).\qquad\text{(7)}
```
The upper bound follows from (2). Fix $`x`$. Each edge out of $`z`$ with event $`E`$ has $`z\in C_E`$, so (6) makes $`f_E(x)`$ within $`C r^{d(x,z)-D_0}`$ of zero or one. For large distance, separate balance at a representative of $`z`$, integrated under the law of $`x`$, gives some outgoing edge with probability near **one** at $`x`$. Follow such an edge. By (2) it decreases $`D(x,\cdot)`$ by at least $`1-2C r^{d(x,z)-D_0}`$, in particular by at least $`1/2`$ outside a fixed ball. Continue until reaching this ball, which must happen by nonnegativity. The total errors from a unit decrease have bounded sum independent of the starting point: replace $`d`$ by the smaller $`D`$ in the exponential and use that the values of $`D`$ are separated by at least $`1/2`$ on the descending path. A final path inside the fixed radius gives the lower bound in (7).

## 6. A bounded final segment certifies earlier decisions

Almost every boundary assignment of bits $`(\mathbf1_E)_{E\in\mathcal A}`$ is in the closure of the side assignments of vertices of $`Y`$. Indeed, walk in $`U`$ from $`o`$ and sample the direction from the current law. Its marginal stays $`\nu_o`$ by harmonicity. On any finite list the probability that some sampled bit differs from the side tends to zero by Section 3 and escape on the corresponding quotients. This proves the assertion for every positive-probability cylinder, and there are countably many. Also all the balance and density identities can be required simultaneously.

At every vertex of $`Y`$ order its neighbors arbitrarily. For a typical direction start at the image of $`o`$ and always take the first edge whose high event holds. Such an edge exists by balance at a representative. Every prefix $`z_0,\ldots,z_n`$ is geodesic: the exponent of the density ratio between its ends equals $`n`$ on this direction, and each edge on any competing path changes the exponent by at most one.

Given such a prefix of positive probability write $`B_n`$ for its cylinder of decisions. We show that all but a bounded number of final decisions are redundant. Choose a fixed positive integer $`M>C_1+1`$. Consider any tested event $`A`$ in a decision at $`z_i`$ with
```math
                          n-M-i>2D_0+3.
```
In particular $`z_i\in C_A`$. On the last $`M`$ edges of the path the total increase in $`D(z_i,\cdot)`$ is at least $`M-C_1>0`$ by (7) and geodesicity. Thus some chosen edge there, say at $`z_j`$, has event $`E`$ with $`f_E(z_i)<1/2`$ by (2). Its bit in the terminal decisions is one.

All of $`C_A`$ is on side zero of $`E`$. To see this join any point of $`C_A`$ to $`z_i`$ by a path of length at most $`D_0`$, which stays away from $`C_E`$ since $`z_j\in C_E`$. Likewise all of $`C_E`$ has one common $`A`$-side, say $`b`$. Then **every** vertex on side one of $`E`$ has $`A`$-side $`b`$. Otherwise the nonempty set with $`E`$-side one and opposite $`A`$-side has no edge leaving it, since neither side can change there. This contradicts connectedness.

By the closure statement this implication holds also for the boundary bits. Hence any assignment satisfying the last $`M`$ decisions has the prescribed earlier bit $`b`$ for that test, as the original cylinder has positive probability. Applying this to every discarded test shows that the last $`M+2D_0+5`$ decisions suffice (or all decisions for a shorter path).

## 7. The arithmetic conclusion

The positive values
```math
                         w_n=\nu_{z_n}(B_n)=q^n\nu_o(B_n)
```
belong to one finite set, including $`w_0=1`$. Indeed under the terminal law only the fixed-radius final tests just proved are needed. Up to translation the finite balls and laws have finitely many possibilities by local finiteness and the finite orbit property. Any neighbor orderings in the ball also have only finitely many possibilities.

For each possible value $`w`$ choose one prefix with that value. The values of its positive children, counted with multiplicity, sum to $`qw`$ by partitioning the cylinder. Thus the vector of distinct values is an eigenvector of a nonnegative integer matrix with eigenvalue $`q`$. This is an algebraic integer and is rational by [the finite local game](ARITHMETIC.md#1-the-obstruction), proving the theorem. $`\square`$

## 8. Scope

The proof actually needs just one commensurability class of step events with separate balance and (1) for the distinct events in that class. The other classes can be omitted after Section 2. Under the earlier gap condition, finite ambiguity in each retained component followed from [the quotient estimate](CHARGES.md#3-a-bound-on-each-coset-graph). Here the geometric and integer-valued martingale arguments allow changes of decision away from the defining event. A general boundary could still contain infinitely many distinct equally ambiguous events. The proof has not ruled that out.
