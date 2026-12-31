# What two moves can learn about one another

[Joint clock problem](JOINT.md) · [Local consequences](NEIGHBORHOODS.md)

## 1. A binary decision that survives further observation noise

Use a sequence of reversible clocks with full state readings. Scale the upper lag to one, write $`n`$ for the scaled activity budget and assume
```math
 \frac{\log M}{n}\to u\log q,\qquad u=\frac{q-1}{q+1}>0,\qquad
           R_{\rm worst}\sim\frac1{n u^2}.
```
Here $`1<q<\infty`$ is fixed and $`n\to\infty`$. Write $`P_s(x,\cdot)=\nu_x^s`$ and use the probability of a directed jump $`e=(x,y)`$ proportional to $`\pi_x k_{xy}`$, with $`k`$ the rates. Write $`n_*`$ for the actual activity, so $`n_*/n\to1`$. At an observation $`v`$ define
```math
 R_e^s(v)=\frac{P_s(y,v)}{P_s(x,v)},\quad
 A_e^s=\{R_e^s\ge1\},\quad S_e^s=1-2\mathbf1_{A_e^s},
 \qquad \delta=q-1/q,\quad p=1/(1+q).
```
Work in the communicating class of $`x`$ and use positive times. On a stationary jump and $`v\sim\nu_x^s`$ we have
```math
 R_e^s(v)=q^{-1}+\delta\mathbf1_{A_e^s}(v)+o_{L^1}(1),\qquad
          \nu_x^s(A_e^s)=p+o_{L^1}(1)                              \qquad\text{(1)}
```
in the time average on $`(0,1)`$. This is [the two-value condition](JOINT.md#5-why-an-average-of-different-ratios-is-problematic) and uniform integrability by reversal as in [the game argument](GAME.md#2-making-a-finite-time-game).

Start an independent walk at $`x`$ after choosing $`e`$. For $`0<s<r\le1`$ the later derivative $`R_e^r(X_r)`$ is the conditional expectation of $`R_e^s(X_s)`$ given $`X_r`$ and $`e`$. Therefore
```math
 \Pr\{S_e^s(X_s)\ne S_e^r(X_r)\}=o(1)                              \qquad\text{(2)}
```
whenever the two times have marginal densities bounded by a fixed constant and are sampled independently of the experiment. Indeed the conditional mean of the earlier indicator differs in $`L^1`$ from the later indicator by $`o(1)`$. The latter is binary, so that error is the probability of disagreement. The choice of jump is independent of the new path given its starting point.

More strongly, for a fixed compact subinterval of $`(0,1)`$ the conclusion holds uniformly over pairs of deterministic times. Use the symmetric experiment that chooses one endpoint of the edge with probability $`1/2`$ to start the walk. Its posterior sign mean $`(1-R_e^s)/(1+R_e^s)`$ decreases in convex order as $`s`$ increases, by the same conditioning. Its mean squared norm averaged over edges is thus nonincreasing and tends to $`u^2`$ in the time average in absolute deviation by (1), also using the reversed edge. Monotonicity gives uniform convergence inside. The squared norm of the difference between earlier and later posterior means is the difference of their squared norms, by orthogonal projection. Comparing each interior time to a later time sampled in a short interval still inside $`(0,1)`$ shows that its posterior has absolute value close to $`u`$ in mean square, uniformly. Here (1) applies at the random comparison time in both orientations. This proves (2) uniformly since the original path law is dominated by twice the symmetric one. It also proves (1) uniformly on such intervals by the identity
```math
 \mathbb E_{\nu_x^s}|R_e^s-r|
   =\mathbb E_{(\nu_x^s+\nu_y^s)/2}
             |(1-Z)-r(1+Z)|,\qquad Z=(1-R_e^s)/(1+R_e^s),
```
where $`r`$ can depend on the sign.

## 2. The response of one decision to a later move

Take $`t\to1`$ as specified below. Choose $`a,b>0`$ with $`a+b<t`$ and write $`h=t-a-b`$. Choose a stationary directed jump $`e=(x,y)`$ and then $`z\sim P_h(x,\cdot)`$. Append a second directed jump $`f=(z,w)`$ with the rate weight $`k_{zw}/n_*`$. This last weight need not sum to one. Write $`\mathcal E_h`$ for the resulting integral. The pair law as a measure is symmetric on exchanging $`e,f`$ by reversibility. The edges point outwards from the middle segment of duration $`h`$.

For any function $`v`$ write $`\nabla_e v=v(y)-v(x)`$. The change in the expected sign for the first edge when moving across the second is
```math
     C_{a,b}(e,f)=\nabla_f P_b S_e^{t-a}.
```
The sign looks at the end of the middle segment plus the additional wait $`b`$. Thus the expectation at $`z`$ is the prediction given the current state $`z`$ for a walk started at $`x`$.

**Reciprocity and size.** Integrate on the triangle $`a,b>0`$, $`a+b<t`$ with ordinary area measure. Then
```math
\begin{aligned}
 n_*\iint\mathcal E_h |C_{a,b}(e,f)-C_{b,a}(f,e)|^2\,da\,db&\to0,
 \\ n_*\iint\mathcal E_h |C_{a,b}(e,f)|^2\,da\,db&\to 1-u^2 .
\end{aligned}                                                       \qquad\text{(3)}
```
For every fixed $`\epsilon>0`$ the second integral with its prefactor restricted to $`h\ge\epsilon`$ goes to zero. The total in (3) counts the jump rates along the middle segment. No per-state rate cap or degree bound is needed. These are necessary conditions, with no assumed tree or infinite-time boundary.

## 3. Why an efficient clock imposes symmetry

Take the estimator clipped and symmetrized in its two arguments, preserving the risk bound by reversibility. Write $`m(s)`$ for its mean at lag $`s`$ and $`D`$ for this estimator multiplied by $`nu`$. The bias bound gives a $`t\in[1-n^{-1/4},1]`$ with $`m'(t)\ge1-o(1)`$. For each edge and each $`v`$, put
```math
       W_e^a(v)=\nabla_e P_a D(v,\cdot).
```
Then
```math
        \int_0^t \mathbb E_{e,v\sim\nu_x^{t-a}}
                   |W_e^a(v)-S_e^{t-a}(v)|^2\,da=o(1).              \qquad\text{(4)}
```
Indeed the integrated mean square of $`W`$ is at most $`n(1+o(1))/n_*`$ by the conditional variance identity for the backward martingale and the risk bound. Its integrated inner product with $`Z=(1-R)/(1+R)`$ equals $`t n u m'(t)/n_*`$. To see this, reverse the oriented edge in the sum to replace the factor $`Z`$ by one against the signed difference of the estimator. The remaining generator derivative of the mean at $`t`$ is independent of the insertion time. Finally $`Z-u S`$ has vanishing integrated mean square by (1). These statements prove (4).

Define
```math
             F_{a,b}(e,f)=\nabla_f P_b W_e^a .
```
It equals $`F_{b,a}(f,e)`$ **exactly** by symmetry of $`D`$. For a fixed edge $`e`$ start at $`x`$ and apply the conditional variance identity for a path of length $`t-a`$ to the terminal variable $`W_e^a-S_e^{t-a}`$. The expected integral of squared martingale jumps equals its variance. Thus (4) gives
```math
 n_*\iint\mathcal E_h |F_{a,b}(e,f)-C_{a,b}(e,f)|^2\,da\,db=o(1).
```
The same bound after exchange proves the first line of (3). Applying the variance identity to the sign alone gives the second line, since the integrated conditional variance tends to $`1-u^2`$ by (1). To restrict to $`h\ge\epsilon`$, use the expected residual conditional variance given the path through time $`\epsilon`$. A predictor is the sign at that intermediate time. Equation (2) gives vanishing error, ignoring a final time interval of arbitrarily small length using the bound one for the variance. This proves all the assertions. $`\square`$

The calculation uses the [response and variance identities](DISSIPATION.md#2-a-lower-bound-at-any-rate). The extra constraint in (3) comes from preserving the equality information in the conditional variance at two insertions of the generator.
