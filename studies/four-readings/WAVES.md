# A pointwise lower bound with an irrational equality orbit

[Five-bit theorem and statement of the wave lemma](FIVE.md#3-a-local-inequality-that-applies-to-every-chain) · [Analytic convergence](WAVES-NEWTON.md)

This proves the wave lemma used for the binary alphabet. We give the leading polynomial, construct approximate solutions through every fixed finite order, then use the [convergence argument](WAVES-NEWTON.md) and extend the resulting inequality to the entire domain. The last step includes the ends where the coefficient of a square vanishes.

## 1. Coordinates and the leading polynomial

Use the frequency $`\omega`$, $`c=\cos\omega`$, $`\rho_0=-c`$ from [the statement](FIVE.md#3-a-local-inequality-that-applies-to-every-chain). In particular $`\sin\omega>0`$. Write $`s=\sin\theta`$ with argument shifts $`s_\pm=\sin(\theta\pm\omega)`$. Define the linear map and radius
```math
     A(v,u)=(u,2cu-v),\qquad
     R(v,u)^2=\frac{v^2+u^2-2cvu}{1-c^2},\qquad
     N(\theta)=(s_-,s).
```
Then $`A N=N_+`$, $`R(N)=1`$, and $`R`$ is a norm. Use $`J(v,u)=(-u,-v)`$, so $`J N(\theta)=N(\omega-\theta)`$ and $`JAJ=A^{-1}`$. Set
```math
    z=(v,u),\quad z'=(u,w),\quad D=w+v-2cu,\quad
        \ell=(1-a^2u^2)(D/2+(\rho-\rho_0)u)^2
                            +a^2(\rho^2u^4-Bu^2)-m_* .
```
We seek
```math
          F(v,u,w)=\ell+(1+a u)H(z')-(1-a u)H(z)\ge0,\qquad
                         H(Jz)=-H(z).                            \qquad\text{(1)}
```

Put $`B_0=3\rho_0^2/2`$, $`C_0=3\rho_0^2/8`$ and
```math
                    W(u)=\rho_0^2u^4-B_0 u^2+C_0 .
```
The angle average of $`W(r\sin\theta)`$ is $`C_0(r^2-1)^2`$. There is a real polynomial $`P`$ of degree at most four with
```math
       W(u)+P(Az)-P(z)=C_0(R(z)^2-1)^2,\qquad P(Jz)=-P(z).       \qquad\text{(2)}
```
Indeed for $`z=r N(\theta)`$ solve the difference equation by dividing each nonzero mode of $`C_0(r^2-1)^2-W(r\sin\theta)`$ by $`\exp(\mathrm i k\omega)-1`$. Each term remains polynomial in $`r\sin\theta,r\cos\theta`$, which are linear forms in $`z`$. The zero-average choice has the required symmetry since $`-P(Jz)`$ solves the same problem with the same normalization. Equivalently reflect the triple $`(v,u,w)`$ at $`D=0`$ to $`(-w,-u,-v)`$.

Begin with $`\rho=\rho_0,\ B=B_0,\ m_*=-C_0 a^2,\ H=a^2 P`$. At $`D=0`$ the order-two coefficient of (1) is exactly the nonnegative right side in (2). At $`a=0`$ the full expression is $`D^2/4`$. Thus there is a quadratic penalty for leaving the recurrence, and a smaller one, of order $`a^2`$, for moving radially away from the unit ellipse. We must make both the value and the derivatives zero along an exact nearby orbit.

## 2. Prescribing values and first derivatives on the orbit

Use an odd $`2\pi`$-periodic $`U`$ close to $`s`$, and write
```math
        S=(U_-,U),\qquad X=(U_-,U,U_+),\qquad
        N_3=(s_-,s,s_+),\qquad e=(0,0,1).
```
The symbol $`X`$ here denotes the triple of real numbers. Write the correction to $`a^2P`$ in a neighborhood of the curve as
```math
                   H_c(S(\theta)+r N(\theta))
                                      =h(\theta)+r k(\theta).     \qquad\text{(3)}
```
These are valid coordinates on a fixed small annulus when $`U`$ is sufficiently close in $`C^1`$. Indeed at $`U=s`$ they are ordinary polar coordinates after a linear change. On a compact subannulus the derivative remains uniformly invertible, local injectivity persists on a fixed neighborhood by comparison with the derivative of the original chart, and separated parameters stay separated by compactness. Use the parity $`h(\omega-\theta)=-h(\theta)`$ and the same for $`k`$. These enforce skew symmetry in (3), since the chart intertwines $`J`$ with $`\theta\mapsto\omega-\theta`$. For now use $`H=a^2P+H_c`$ only near the curve.

We require the scalar and vector equations
```math
                F(X(\theta))=0,\qquad
                       G(\theta)=\nabla F(X(\theta))=0.           \qquad\text{(4)}
```
Here the gradient treats the three arguments as independent. Their residuals always satisfy
```math
                (F(X))'=G\cdot X'.
```
Consequently once the value is fixed, it suffices to kill the gradient on two transverse vectors. At $`U=s`$ use $`N_3,e`$, which together with $`X'`$ form a basis because the first two components of $`X'`$ and $`N_3`$ have determinant $`\sin\omega`$.

## 3. Approximation through any fixed finite order

For each fixed large $`n`$ there are polynomials in $`a`$ with trigonometric polynomial coefficients that solve (4) up to $`O(a^{n+1})`$ on a fixed complex strip, with the same order for any fixed number of derivatives on a smaller strip. They have expansions
```math
 \begin{aligned}
    U=s+O(a^2), & h,k=O(a^3),
    \\ \rho=\rho_0+O(a^2), & B=B_0+O(a),\quad m_*=-C_0a^2+O(a^3).
 \end{aligned}                                                     \qquad\text{(5)}
```

Here are explicit recursive rules. At each order $`j\ge2`$ write $`V,\eta,\nu,\sigma,\mu`$ for the new coefficients of $`U,h,k,\rho,m_*`$ at $`a^j`$ and $`b`$ for the new coefficient of $`B`$ at $`a^{j-2}`$. For $`j=2`$ the leading choices for $`m_*,B`$ have already been included, so use zero further changes to those two. The new terms at order $`j`$ enter (4) through the linearization at amplitude zero. Derivatives of (3) use the inverse frame $`(N',N)`$ there. At higher orders all operations at a fixed order still give finite trigonometric polynomials, since the frame determinant has nonzero constant leading term.

The added value at order $`j`$ is
```math
                       \eta_+-\eta-\mu-b s^2 .                   \qquad\text{(6)}
```
The added gradient paired with $`N_3`$ is
```math
                              \nu_+-\nu-2b s^2 ,                 \qquad\text{(7)}
```
and paired with $`e`$ it is
```math
     \tfrac12 (V_-+V_+-2cV)+s\sigma
                     -\frac{\sin\theta}{\sin\omega}\eta_+'
                     +\frac{\cos\theta}{\sin\omega}\nu_+.        \qquad\text{(8)}
```
To verify (7), both state pairs move radially when the triple is varied by $`N_3`$. To verify (8), the final pair receives $`(0,1)`$, whose coordinates in $`(N_+',N_+)`$ are $`(-\sin\theta,\cos\theta)/\sin\omega`$. The remaining terms in (8) are from the square in $`\ell`$. Variations $`V`$ in the chart of (3) do not contribute to these added terms, since the correction starts from zero at $`a=0`$.

At $`j\ge3`$ first choose $`b`$ to cancel the mean in the radial equation (7), including its known residual. Its coefficient in the mean is $`-1`$. Then use $`\mu`$ to cancel the mean in the value equation. Solve (6) and (7) for the nonconstant Fourier coefficients of $`\eta,\nu`$ by division as in Section 1. The mean of $`\eta`$ can be set to zero. The remaining equation (8) has two resonant modes, sine and cosine at frequency one. Choose $`\sigma`$ and the mean of $`\nu`$ to cancel them, respectively. On every other mode the coefficient of $`V`$ is $`\cos(j'\omega)-c`$ at frequency $`j'`$, nonzero since the rotation is irrational. Set the fundamental coefficients of $`V`$ to zero.

For $`j=2`$ the value and radial residuals already vanish by (2), so the same procedure applies with $`\eta=0`$ and constant $`\nu`$. At each order average the resulting solution with its image under
```math
      V(\theta)\mapsto-V(-\theta),\qquad
    (\eta,\nu)(\theta)\mapsto-(\eta,\nu)(\omega-\theta)
```
leaving the real parameters unchanged. This is legitimate because (1) transforms under reversal of the triple with sign change, and all lower orders have this symmetry. After the scalar equation is solved the tangential gradient vanishes as well, by the identity after (4). Thus this averaging preserves the full solution at order $`j`$. At order two it removes the constant $`\nu`$, giving the order of $`k`$ in (5). This finishes the recursion.

We now invoke the [convergence proof](WAVES-NEWTON.md). It gives exact solutions of (4) for every sufficiently small positive $`a`$ satisfying (5) in at least $`C^4`$ on the real circle. Only a fixed finite truncation of the recursion is required. Its series need not converge as a series in $`a`$.

## 4. The sign and equality set in a bounded region

First on a fixed annular neighborhood use the first two coordinates $`z=S(\theta)+rN(\theta)`$ and take $`D`$ as third coordinate, with $`w=2cu-v+D`$. The proposed orbit is at
```math
                     r=0,\qquad D=D_*(\theta)=U_-+U_+-2c U=O(a^2).
```
In a sufficiently small fixed neighborhood of $`r=D=0`$ both state pairs are in the chart. For bounded variables the expansion is
```math
 F=D^2/4+a^2 C_0\big(R(z)^2-1\big)^2
                         + a^2 D\,Q(z,D)+O_{C^2}(a^3),          \qquad\text{(9)}
```
where $`Q`$ and its first two derivatives are bounded uniformly. Indeed at $`D=0`$ this is (2) up to the stated error, including the $`O(a^4)`$ effect of $`(\rho-\rho_0)^2`$. All other polynomial terms beyond $`D^2/4`$ in (1) have a factor $`a^2`$ and their difference from $`D=0`$ has a factor $`D`$. The correction (3) costs $`O_{C^2}(a^3)`$. The expansion also holds with $`C^2`$ control in the coordinates $`(\theta,r,D)`$.

At $`a=0`$ the second $`r`$ derivative of the coefficient $`C_0(R(z)^2-1)^2`$ at $`r=0`$ is $`8C_0>0`$. Hence, shrinking the fixed neighborhood, the $`rr`$ entry of the Hessian of $`F`$ in $`(r,D)`$ is at least $`c_2 a^2`$, its $`DD`$ entry is at least $`1/4`$, and its mixed entry is $`O(a^2)`$. This gives a positive definite Hessian there. For each fixed $`\theta`$ integrate along straight lines from $`(0,D_*)`$, using the zero value and gradient in (4). The result is nonnegative, with equality only on the orbit.

## 5. Extending to all triples, including zero outgoing probabilities

It remains to give a bounded potential on the whole plane. The issue at large radius is that $`u`$ may still be small even when the pair $`(v,u)`$ is large. A cutoff to zero alone would leave the negative part of $`W(u)`$ unaccounted for.

Choose a fixed $`k_0>1+\max(0,-\min W)`$ and then $`L`$ so large that $`W(u)>2k_0+1`$ for $`|u|\ge L`$. Let $`\chi`$ be a smooth even function between zero and one, zero for $`|u|\le L`$ and one for $`|u|\ge2L`$. Define
```math
                  P_f(v,u)=k_0\{\chi(u)-\chi(v)\}.
```
This is skew under $`J`$. On the unperturbed recurrence $`w=2cu-v`$, for all sufficiently large $`R(v,u)`$,
```math
            W(u)+P_f(u,w)-P_f(v,u)\ge1 .
```
For $`|u|\le L`$ at least one of $`|v|,|w|`$ is then at least $`2L`$. For $`|u|\ge L`$ use the choice of $`L`$. Choose a smooth cutoff in $`R`$ equal to one up to a sufficiently large fixed radius and zero past twice that radius. Use it to interpolate from $`P`$ to $`P_f`$, calling the result $`\widetilde P`$. Both endpoints of an unperturbed transition have the same radius. Thus
```math
        W(u)+\widetilde P(Az)-\widetilde P(z)
                  \ge \min\{C_0(R(z)^2-1)^2,1\},                \qquad\text{(10)}
```
and $`\widetilde P`$ is bounded with bounded derivatives.

Define $`H=a^2\widetilde P+H_c`$ using a smooth cutoff of $`H_c`$ to zero inside the chart boundary in (3), depending only on the transverse coordinate $`r`$, equal to one near zero. This preserves the skew symmetry and the uniform $`O_{C^2}(a^3)`$ bound on the correction. Keep both cutoffs inactive near the equality curve.

For $`|u|`$ larger than a fixed sufficiently large number and $`|u|\le1/a`$, (1) is strictly positive. Indeed the first square is nonnegative, both factors $`1\pm a u`$ are bounded by two, and the fourth power in $`a^2(\rho^2 u^4-Bu^2)`$ dominates the bounded multiples of $`a^2`$, since $`\rho\to\rho_0>0`$. This includes $`|u|=1/a`$.

For the remaining bounded $`u`$ and arbitrary $`v,w`$, the first square is bounded below by $`D^2/10-O(a^4)`$ for small $`a`$. The change in the potential from replacing $`z'`$ by $`Az`$ costs at most $`C a^2 |D|`$ in absolute value. Hence by (10) and absorption of this cost,
```math
 F\ge D^2/20 +a^2\min\{C_0(R(z)^2-1)^2,1\}-O(a^3).
```
This is strictly positive outside any fixed neighborhood of $`R(z)=1,D=0`$ for small $`a`$. A sufficiently small such neighborhood is covered by Section 4. This proves the global inequality with exactly the stated equality set. $`\square`$

## 6. Relation to perturbative methods

The distinction between a formal approximation and a convergent nearby solution is fundamental to KAM theory. Compare [de la Llave on one-dimensional equilibrium problems](https://web.ma.utexas.edu/mp_arc/c/05/05-310.pdf#page=1) and [Su and de la Llave on quasiperiodic Frenkel–Kontorova equilibria](https://arxiv.org/pdf/1104.5274#page=1). Here an unknown transfer function enters with **unequal** coefficients $`1\pm a u`$ fixed by the probabilities of a binary chain. We construct both its derivatives along a closed curve and the curve itself. We prove the required iteration directly. None of these references is being used to assert that a local stationary solution globally optimizes the observed statistic.
