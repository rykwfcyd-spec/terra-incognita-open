# Bounded relative entropy gives only finitely many translated laws

[Kernel construction](SYNCHRONY.md) · [Change of variables](LAW.md)

Continue to assume eventual agreement for every fixed pair on the support of the two-value full boundary. Put $`D(g)=D(\nu_g\Vert\nu)/\log q=D(\nu\Vert\nu_g)/\log q`$. Consider the orbit of **measures** $`\mathcal Y=\{\nu_g:g\in G\}`$, counting equal laws once.

**Theorem.** For each finite $`R`$, the set of laws with $`D(g)\le R`$ is finite. In fact
```math
             D(g)\le \|H_g\|_\infty\le C(1+D(g)).\qquad\text{(1)}
```
Thus the orbit has an invariant proper integer metric $`\|\log_q(d\nu_x/d\nu_y)\|_\infty`$. On distinct laws the additive constant in (1) can be absorbed into a multiplicative constant. The orbit graph with edges between $`\nu_x,\nu_{xs}`$ for supported steps is locally finite, even if there are many representatives of a law.

## Proof

Recall that $`B_\xi`$ has uniformly bounded exponential moments for a small positive exponent of its absolute value and $`\xi\mapsto B_\xi`$ is continuous into $`L^2(\nu)`$. By [the integral identity](SYNCHRONY.md#3-a-symmetric-kernel-from-limiting-differences),
```math
                  H_g(\xi)+D(g)=\int B_\xi\,d\nu_g .
```
For any $`t>0`$ small enough Jensen's inequality applied under $`\nu_g`$ gives
```math
         t\int |B_\xi|\,d\nu_g
                    \le D(g)+\log_q\int q^{t|B_\xi|}\,d\nu .
```
This proves (1), the first inequality being the mean bound.

For $`D(g)\le R`$ we now have $`K_g\le q^{C(1+R)}`$. In particular
```math
     |H_g(\xi)-H_g(\eta)|\le q^{C(1+R)}\|B_\xi-B_\eta\|_{L^1(\nu)}.
```
Cover the compact space $`X`$ by finitely many sets on each of which the right side is less than one. By integrality every one of these heights is constant on each set. Its possible values form a fixed finite set by (1), proving finiteness of the family and of the laws. All adjacent laws have log ratio of norm one. Translation preserves the norm by equivalence of the laws. This proves all the assertions. $`\square`$

The proof uses neither uniform decay of responses nor the distribution formula (1) of [the preceding note](LAW.md). A bounded entropy range controls whole laws. On a product one coordinate can go to infinity while a step in a different coordinate still has an ambiguous outcome. Finiteness on bounded entropy sets alone therefore does not give the [finite ambiguity condition](DECAY.md).
