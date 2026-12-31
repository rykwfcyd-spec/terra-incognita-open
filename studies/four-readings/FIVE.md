# Five consecutive bits can require a continuous angle

[Overview](README.md) · [Four-bit boundary](COUNTABLE.md) · [Six-bit construction](SIX.md)

## 1. Statement

A stationary Markov chain is called an equilibrium explanation when its stationary edge law is symmetric. Its display is a function of the current state. Allow arbitrary standard Borel state spaces.

**Theorem.** For binary observations the minimum length of a consecutive word distribution that can exclude all countable equilibrium explanations, while admitting an equilibrium explanation, is **five**. There are such five-bit distributions

- unchanged under exchanging colors,
- strictly positive on all 32 words,
- arbitrarily close to five independent fair bits,
- each determining a particular angle with positive continuous density and its motion in **every** equilibrium explanation.

More precisely, in each example the bit and angle together form a Markov factor. Given even the full state, their next pair has the same transition law in all the explanations. Thus all longer observed distributions agree. At any finite lag the stationary law of the two hidden endpoints is singular relative to the product of their marginals.

The lower bound is [the countable realization theorem at four](COUNTABLE.md), with no color symmetry required. At four with color symmetry there is even [a finite explanation](SYMMETRIC.md). For a different comparison, allowing three colors lets [four positions and rational input](THREE-COLORS.md) force a continuous angle.

Here the input is the exact distribution of a short record. The proof uses an analytic construction at small amplitude.

## 2. The statistic available at five

Let a sign $`A`$ on the edge from hidden state $`X`$ to $`Y`$ be $`+1`$ on changing color and $`-1`$ otherwise. Write
```math
 x=x(X)=\mathbb E[A\mid X],\quad y=x(Y),\qquad
 g(X)=\mathbb E[y\mid X],\quad h(X)=\mathbb E[Ay\mid X].
```
These three functions are conditional means of observable tests of the next two steps, using respectively the first sign, the second sign and their product. In equilibrium their pairwise inner products are given by five consecutive bits. Use a reversed two-step test on the left and a forward one on the right of the center, which are independent conditional on $`X`$. For real $`\rho,b`$ we can therefore evaluate
```math
     \mathcal J_{\rho,b}
       =\big((1-\rho)^2-b\big)\mathbb E x^2
            -2\rho\,\mathbb E[xg]+2\rho\,\mathbb E g^2
                      -(1-2\rho)\mathbb E h^2 .                  \qquad\text{(1)}
```
This is a **linear** function of the five-bit law.

At the present state put $`p_s=(1+s x)/2`$ for $`s=\pm1`$. Independently sample a neighbor for each sign from its conditional transition and write $`Y_s`$ for the **value** of $`x`$ at that neighbor. Use any fixed value in $`[-1,1]`$ if the sign is impossible. Write $`V_s`$ for the conditional variance of $`Y_s`$ at this state. We have the exact identity
```math
\begin{split}
 \mathcal J_{\rho,b}
   ={}&\mathbb E\left[(1-x^2)
            \left(\frac{Y_++Y_-}{2}-\rho x\right)^2
                        +\rho^2 x^4-bx^2\right]
      \\ &+(1-4\rho)\,\mathbb E\sum_{s=\pm1} p_s^2 V_s.              \qquad\text{(2)}
\end{split}
```
In particular an extra random choice among predictions at a given sign costs a nonnegative amount when $`\rho<1/4`$.

To check (2) let $`m`$ be the simple average of the two conditional neighbor means. Then $`g-xh=(1-x^2)m`$ and
```math
\begin{split}
   \mathbb E x^2-\mathbb E h^2
       &=\mathbb E[(1-x^2)m^2]+\mathbb E\sum_s p_s V_s,
   \\ \mathbb E(g^2+h^2)
       &=\mathbb E x^2+\mathbb E[x^2h]-2\mathbb E\sum_s p_s^2 V_s .
\end{split}
```
For the first equality expand the conditional second moment of $`y`$. For the second use $`g^2+h^2=2\sum_s p_s^2(\mathbb E[Y_s\mid X])^2`$, and reverse the edge in $`\mathbb E[(1+Ax)y^2]`$. Substitution proves (2), since the independent draws in the square add $`(1-x^2)(V_++V_-)/4=\sum_s p_s(1-p_s)V_s`$.

## 3. A local inequality that applies to every chain

Choose
```math
             \omega=2\pi\sqrt2/5,\qquad c=\cos\omega,\qquad
                    \rho_0=-c\in(0,1/4).
```
The following analytic result is proved in [the calibration](WAVES.md), with its [convergence proof](WAVES-NEWTON.md). The shift of a function by $`\pm\omega`$ is denoted by a subscript $`\pm`$.

**Wave lemma.** For all sufficiently small $`a>0`$ there are real numbers
```math
  \rho=\rho_0+O(a^2),\qquad B=\tfrac32\rho_0^2+O(a),\qquad
                   m_*=-\tfrac38\rho_0^2 a^2+O(a^3),
```
and an odd real analytic $`2\pi`$-periodic $`U`$ with $`U(\theta)=\sin\theta+O(a^2)`$ in $`C^2`$. The curve $`(U_-,U)`$ is embedded. There is a bounded continuous function $`H`$ of two real variables with $`H(-w,-u)=-H(u,w)`$ such that whenever $`v,u,w\in[-1/a,1/a]`$,
```math
\begin{split}
 0\ \le\ & (1-a^2u^2)\left(\frac{v+w}{2}+\rho u\right)^2
           +a^2(\rho^2u^4-Bu^2)-m_*
          \\ & +(1+a u)H(u,w)-(1-a u)H(v,u).                     \qquad\text{(3)}
\end{split}
```
Equality holds precisely at $`(v,u,w)=(U_-,U,U_+)(\theta)`$.

Apply (3) to $`u=x/a`$, $`w=-Y_+/a`$, $`v=-Y_-/a`$. The last two terms have mean zero. Indeed by the skew symmetry of $`H`$ their sum is
```math
              2\sum_s p_s H(s x/a,-s Y_s/a).
```
On averaging, each sign sees the actual stationary edge restricted to that sign. Reversing it negates its $`H`$ value. Consequently (2) yields for every equilibrium chain
```math
                     \mathcal J_{\rho,a^2 B}\ge a^2 m_* .        \qquad\text{(4)}
```
All state spaces, all mixtures, endpoints with a missing sign and any dependence among hidden variables are covered by this inequality.

## 4. A source attaining the bound

Give the bit initial probabilities $`1/2,1/2`$ independent of an angle $`\theta`$. At each step take sign $`s`$ with probability
```math
                   p_s(\theta)=\frac{1+s a U(\theta)}2 .
```
Follow the corresponding bit rule, and send the angle to $`-\theta-s\omega`$. Both sign probabilities are bounded away from zero. At the angles the density $`\pi`$ against uniform measure is the unique even positive continuous density satisfying
```math
   \pi(\theta)(1+a U(\theta))
                  =\pi(\theta+\omega)(1-a U(\theta+\omega)).     \qquad\text{(5)}
```
For existence, take logarithms and solve the difference equation. The right hand side for $`\log\pi(\theta+\omega)-\log\pi(\theta)`$ is $`\log(1+aU)-\log(1-aU_+)`$, of mean zero by oddness. Its Fourier coefficients decay exponentially, while $`|\exp(\mathrm i k\omega)-1|\ge c_1/|k|`$ for nonzero integers $`k`$ by the quadratic irrational. This gives an analytic real solution unique up to a constant. Reflection about zero gives another solution by oddness, hence the normalized density is even. Identity (5) proves detailed balance for the two sign involutions.

At this source $`x=a U(\theta)`$ and the two neighboring predictions are $`-a U_+`$ and $`-a U_-`$. Thus each variance term vanishes and (3) has equality everywhere used. This proves attainment of (4). The input word probabilities are given by integrating the product of the four specified sign probabilities along these reflections against $`\pi`$, times $`1/2`$ for the initial bit. They have the positivity, symmetry and independence limit in Section 1.

## 5. Equality cases

In any explanation supplying these five readings, (4) must be an equality. The elementary square identity and the wave lemma force both signs to be possible almost surely, since $`|aU|<1`$. Also, conditional on the state and the sign, the next prediction is a single value. Denote the two values by $`y_+,y_-`$. The triple
```math
                       (-y_-/a,\ x/a,\ -y_+/a)
```
lies on the equality curve almost surely. Its first two coordinates determine $`\theta`$ uniquely by the embedding. These are measurable functions of the hidden state. If the same construction is made using the opposite orientation, it gives the triple with order reversed and all signs negated, hence angle $`-\theta`$.

Across an edge of sign $`s`$ the return sign is also $`s`$. Reversibility implies that the next state's prediction of its neighbor value in direction $`s`$ equals the original $`x`$, almost surely on that edge. After a $`+`$ move the new pair of **last** coordinates is therefore $`(-U_+,-U)`$, the last two coordinates at $`-\theta-\omega`$. After a $`-`$ move its **first** pair is $`(-U,-U_-)`$, at $`-\theta+\omega`$. Each pair identifies the angle since the two curves differ only by a phase shift. This gives exactly the update from Section 4, even conditional on all hidden information at departure.

Finally divide the projected stationary measure on bit and angle by the density $`\pi`$ in (5). The result is invariant under both sign actions by reversal and the strictly positive reference edge densities. Their composition changes the bit and rotates by $`2\omega`$ up to sign. Squaring gives an irrational rotation on each bit. Thus the divided measure is uniform on each circle and the masses are equal. Normalization proves uniqueness. At every finite lag, given the first angle, the second belongs to a fixed finite list of images. Under independent stationary draws this has probability zero. This proves the singularity assertion and completes the theorem given the wave lemma. $`\square`$

## 6. What led here

In (2) it is the **unweighted** average of both possible predictions that produces a linear rotation at leading order. The same identity charges a fourth moment even though that moment alone need not be measured by five positions.

This proof requires a nonlocal optimization over explanations but uses a local inequality valid on the whole prediction interval. In particular, waves seen only in a limit of near optimizers, or even exact stationary waves with a local second variation test, would not prove the result. The analytic construction and comparisons with earlier methods are in the next two files. The construction has a small-amplitude existence range without an optimized numerical cutoff.
