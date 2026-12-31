# Convergence of the value and gradient equations

[Pointwise inequality](WAVES.md) · [Five-bit theorem](FIVE.md)

We prove existence for [equations (4) of the wave lemma proof](WAVES.md#2-prescribing-values-and-first-derivatives-on-the-orbit). We keep the frequency $`\omega`$ fixed. The scalar $`\rho`$ of the observed statistic will remove a mean obstruction. The iteration deals with both the freedom to shift phase and the small radial curvature. No general persistence theorem is needed.

Use all notation of [the preceding file](WAVES.md), in particular $`F(v,u,w)`$, its residual $`F(X(\theta))`$ and the gradient $`G=\nabla F(X)`$. In this file $`f`$ denotes the scalar residual. A prime on a periodic function means derivative in $`\theta`$. Let
```math
         \zeta=X',\qquad T=S',\qquad
         J_F=\nabla^2 F(X),\qquad
         Z=(V_-,V),\quad Y=(V_-,V,V_+)
```
where $`V`$ will be a correction to $`U`$. Two exact identities even before solving the equations are
```math
                         f'=G\cdot\zeta,\qquad J_F\zeta=G'.        \qquad\text{(1)}
```

We first describe a step on real analytic approximations with the parities of [Section 2](WAVES.md#2-prescribing-values-and-first-derivatives-on-the-orbit). They obey the orders (5) there through ten derivatives, with fixed constants. The width of analyticity and all estimates needed to iterate are given in Sections 5–6. The coefficients $`B`$ are kept at their values in a sufficiently high finite approximation.

## 1. The value equation and the derivative data

Put $`m_\pm(\theta)=1\pm aU(\theta)`$. Use the normalized positive even function $`\pi`$ with
```math
                      W=\pi m_+,\qquad W_-=\pi m_- .             \qquad\text{(2)}
```
It exists for every odd approximation by the logarithmic difference equation in [the source construction](FIVE.md#4-a-source-attaining-the-bound). In particular $`W,\pi=1+O(a)`$ on the real circle.

Change $`\rho`$ by $`\sigma`$ and $`m_*`$ by $`\mu`$. Use $`\ell_\rho`$ for the derivative of the polynomial $`\ell`$ at fixed triple. Add a variation of the transfer function at **fixed spatial points**, with value $`\eta`$ on $`S`$ and gradient $`p`$ there specified by
```math
                            p\cdot T=\eta',\qquad p\cdot N=\nu .  \qquad\text{(3)}
```
These two equations are invertible since $`(T,N)`$ is close to $`(N',N)`$. Here $`\nu`$ is free. Take $`\eta,\mu`$ to solve
```math
             f+\sigma\ell_\rho(X)-\mu+m_+\eta_+-m_-\eta=0.       \qquad\text{(4)}
```
Choose $`\mu=\int\pi(f+\sigma\ell_\rho(X))`$, integrating against uniform angle measure. Multiplication of (4) by $`\pi`$ leaves the difference $`W\eta-W_-\eta_-`$. Solve by Fourier division with $`W\eta`$ of mean zero. The omitted variation of the value due to moving $`X`$ is $`G\cdot Y`$.

To implement a variation of the function at **fixed** points in the chart of [equation (3)](WAVES.md#2-prescribing-values-and-first-derivatives-on-the-orbit), take the following changes of its actual stored coefficients, simultaneously with $`U\mapsto U+V`$:
```math
 \Delta h=\eta+\nabla H_c(S)\cdot Z,\qquad
 \Delta k=\nu+ N\cdot\nabla^2 H_c(S) Z .                          \qquad\text{(5)}
```
Indeed the new point is displaced by $`Z`$ and the normal vector $`N`$ is fixed. Differentiating the value equation along the chart gives the tangential component of the first derivative variation, and the second formula gives the normal component. Equivalently the total change to first order in $`\nabla H_c(S)`$ is $`p+\nabla^2 H_c(S)Z`$. This uses only the value and derivatives on the curve. There is no need to extend arbitrary function data from a strip to a complex neighborhood of fixed width in the plane.

For a value-gradient pair $`\eta,p`$ abbreviate the variation in the spatial gradient of the transfer terms by the three-vector
```math
 \mathcal B(\eta,p)=m_+(0,p_{+,1},p_{+,2})
           -m_-(p_1,p_2,0)+a(\eta_++\eta)(0,1,0).                 \qquad\text{(6)}
```
The two components of $`p_+`$ are evaluated at $`\theta+\omega`$. The full gradient after the linear step, before quadratic remainders, is
```math
             G+\sigma\nabla\ell_\rho(X)+\mathcal B(\eta,p)
                                    +J_F Y.                    \qquad\text{(7)}
```
By differentiation of (4), the terms in (7) preceding $`J_F Y`$ have dot product zero with $`\zeta`$.

## 2. Coordinates for a consistent displacement

Use the frame
```math
        Y=\xi\zeta+r N_3+d e,\qquad
        (0,1)=Q T_+ + K N_+ .
```
The first pair of components of $`Y`$ is $`\xi T+rN`$, the last pair is $`\xi T_++rN_++d(0,1)`$. Thus the triples really have the form $`(V_-,V,V_+)`$ if and only if
```math
                r-r_++K d=0,\qquad \xi_+-\xi=Qd .               \qquad\text{(8)}
```
We have
```math
                Q=-\sin\theta/\sin\omega+O(a^2),\qquad
                K=\cos\theta/\sin\omega+O(a^2).                 \qquad\text{(9)}
```
For the second difference in (8) we must arrange $`\int Q d=0`$. The solution $`\xi`$ can then be taken of mean zero. In (7) the term $`\xi J_F\zeta=\xi G'`$ will be left as an error. Also the component along the tangent of $`J_F(rN_3+d e)`$ is controlled by $`(r N_3+d e)\cdot G'`$ by symmetry. These terms will be quadratic at the next step. This reduction avoids inversion of an operator with many nearly resonant phase modes.

Write $`D_0`$ for the matrix with columns $`N_3,e`$. With $`p^0`$ from (3) at $`\nu=0`$, set
```math
       M=\pi D_0^{\mathsf T} J_F D_0,\qquad
       b=\pi D_0^{\mathsf T}\big(G+\sigma\nabla\ell_\rho(X)
                                           +\mathcal B(\eta,p^0)\big).
```
Here $`b=b_0+\sigma b_1`$. Pair the remaining part of (6), from $`\nu`$, with the transverse displacement $`rN_3+d e`$ and multiply by $`\pi`$. This gives
```math
                  W\nu_+(r+Kd)-W_-\nu r .
```
Consequently the two transverse equations and the first condition in (8) are exactly
```math
 \begin{split}
              M z+\mathcal L^* t&=-b,\qquad \mathcal L z=0,
           \\ z&=(r,d),\qquad
           \mathcal L z=r-r_++K d,\qquad
           \mathcal L^* t=(t-t_-,K t),\quad t=W\nu_+ .
 \end{split}                                                     \qquad\text{(10)}
```
All adjoints here are for uniform angle measure at real arguments.

## 3. Real inverse with polynomial cost

The matrix $`M`$ is symmetric with uniform real bounds
```math
 \begin{split}
    c_1 a^2\le M_{11}\le c_2 a^2,\qquad
          |M_{12}|\le c_2 a^2,\qquad M_{22}=1/2+O(a),
                 \\ z^{\mathsf T}M z\ge c_3(a^2r^2+d^2).
 \end{split}                                                     \qquad\text{(11)}
```
Indeed at the approximate curve the variable $`D=w+v-2cu`$ is $`O(a^2)`$, and the directions $`N_3,e`$ in the triple are the $`r,D`$ directions of [the expansion (9)](WAVES.md#4-the-sign-and-equality-set-in-a-bounded-region). That expansion requires just the estimates (5) of that file. The leading radial entry divided by $`a^2`$ tends to $`8C_0`$, and $`\pi=1+O(a)`$.

The operator $`\mathcal L`$ has a bounded right inverse on real or complex $`L^2`$ with a constant independent of small $`a`$. Indeed $`K^2+K_-^2`$ is bounded below by (9). For an input $`l`$ set
```math
    r=\frac{K_-^2 l}{K^2+K_-^2},\qquad
    d=K\left(\frac{l}{K^2+K_-^2}+\frac{l_+}{K_+^2+K^2}\right).
```
Then $`r-r_++K d=l`$. This construction works even at a zero of $`K`$.

Thus the block operator on the left in (10) has inverse of norm $`O(a^{-2})`$ on $`L^2`$, allowing data in **both** equations. First lift the second datum by the right inverse. On $`\ker\mathcal L`$ solve for the remaining $`z`$ using the compression of $`M`$, bounded below by $`c_3a^2`$. The residual in the first equation belongs to the range of $`\mathcal L^*`$, closed with a bounded inverse there by the right inverse of $`\mathcal L`$. This fixes $`t`$ with the asserted bound.

## 4. The mean obstruction is adjustable

Let $`z_j=(r_j,d_j)`$ solve (10) for $`b_j`$ with $`j=0,1`$. We claim that
```math
                         \int Q d_1\longrightarrow 1/\sin\omega . \qquad\text{(12)}
```
In particular $`\sigma=-\int Q d_0/\int Q d_1`$ solves the mean condition of (8).

For the coefficient of $`\sigma`$ in (4), the input $`\ell_\rho(X)`$ is $`O(a^2)`$ with at least four derivatives. This follows from $`D(X)=O(a^2)`$, $`\rho-\rho_0=O(a^2)`$. Its contribution to $`\eta`$ is $`O(a^2)`$ through one derivative by Fourier division and (2), as quantified below. The direct gradient of $`\ell_\rho`$ has leading term $`s(1,-2c,1)`$, with error $`O(a^2)`$. This term vanishes on $`N_3`$ and pairs to $`s`$ with $`e`$. Thus
```math
                        b_1=(O(a^2),\ s+O(a)).
```
Use the bounded trial $`d^*=-2\sin\theta`$. At $`K^*=\cos\theta/\sin\omega`$ the right side $`K^* d^*`$ has mean zero and finite Fourier support. Choose a bounded trigonometric $`r^*`$ with $`r^*_+-r^*=K^*d^*`$. Correct $`(r^*,d^*)`$ to $`\bar z\in\ker\mathcal L`$ at a cost $`O(a^2)`$ in $`L^2`$ by (9) and the right inverse. Then $`M\bar z+b_1`$ is $`O(a^2),O(a)`$ in its respective $`L^2`$ components by (11).

Test the difference from (10) against $`z_1-\bar z`$. The multiplier drops out. Coercivity and Cauchy–Schwarz give
```math
                     a\|r_1-\bar r\|_2+\|d_1-\bar d\|_2\le C a .
```
Therefore $`d_1\to-2\sin\theta`$ in $`L^2`$. This proves (12). This argument uses only real bounds and does not assume an inverse uniformly bounded in amplitude for the radial variable.

## 5. Analytic control through one step

For clarity we give loose powers sufficient for convergence. Use the supremum norm $`\|\cdot\|_s`$ on $`|\mathrm{Im}\theta|<s`$, componentwise, and $`\|\cdot\|_{s,j}`$ also including derivatives through order $`j`$. The notation $`s`$ as a strip index is separate from $`\sin\theta`$ above. Keep $`a^4/2<s\le a^4`$ and $`0<\lambda<s-a^4/2`$. In the step below spend the width $`\lambda`$ in a fixed number of equal parts, for example twenty. All constants are independent of the current widths.

The orders in (5) of [the approximation proof](WAVES.md#3-approximation-through-any-fixed-finite-order) are assumed in $`\|\cdot\|_{s,10}`$, with fixed constants. Set $`R_0=\|f\|_s+\|G\|_s`$. We use three elementary estimates.

1. Cauchy estimates cost $`C_j\lambda^{-j}`$ for $`j`$ derivatives on a smaller strip. Inverting a mean-zero difference of step $`\omega`$ costs $`C\lambda^{-2}`$ in supremum norm. Indeed the Fourier coefficients before division are at most $`\|g\|_s e^{-|k|s}`$ and division costs $`C|k|`$, by factoring $`2k^2-25m^2`$ with $`m`$ a nearest integer to $`k\sqrt2/5`$. With $`j+3`$ derivatives bounded on the old strip the inverse has $`j`$ bounded derivatives on that same strip, by the summable series with terms $`O(|k|^{-2})`$. In particular (2) has $`W,\pi=1+O(a)`$ with seven derivatives, by applying this to the logarithms. The division for the parameter term in (4) used in Section 4 is justified in exactly the same way.
2. The chart calculations are local on the circle. The first derivatives of $`H_c`$ in (3) of the preceding file are obtained by inverting $`(T,N)`$ against $`(h',k)`$. Its Hessian is determined by differentiating that gradient along $`T`$ and using $`N^{\mathsf T}(\nabla^2 H_c)N=0`$ since (3) is linear in its radial coordinate. These formulas give uniformly bounded coefficients with several bounded derivatives on the strip, since the frame determinant stays away from zero. In particular $`M,K`$ have uniformly bounded first derivatives.
3. The analytic inverse cost for (10) on losing a part of the width is at most $`C a^{-2}\lambda^{-1}`$ in supremum norm. To see this, translate **all** coefficients vertically by the same amount of absolute value below $`s`$. In the translated equations $`\mathcal L^*`$ still means the displayed difference formula, with no complex conjugation of the translated coefficients. The change of the block operator on $`L^2`$ is $`O(s)`$ by estimate 2. The inverse from Section 3 persists by the geometric series since $`s a^{-2}\le a^2`$. For a complex translation $`z`$ with $`|\mathrm{Im} z|<s`$ solve on the real circle with the translated coefficients and data. Real translations are isometries and the solutions depend holomorphically on $`z`$ as $`L^2`$ functions by local inversion. For real $`z`$ they are just translates of the original solution by uniqueness. By analytic continuation their $`k`$th Fourier coefficients equal the original ones times $`e^{\mathrm i kz}`$. Thus the original solution's coefficients are bounded by $`C a^{-2} e^{-|k|s}`$ times the input strip norm. Summing on a smaller strip proves the claim.

We record how these estimates combine. The changes computed in Sections 1–4, including $`V,\Delta h,\Delta k,\sigma,\mu`$, obey
```math
     \|\text{changes}\|_{s-\lambda,10}
                         \le C a^{-4}\lambda^{-30} R_0 .         \qquad\text{(13)}
```
Here is one count of the losses, using intermediate strips. For the part at $`\sigma=0`$, (4) through one derivative costs $`C\lambda^{-3}R_0`$. The transverse right hand side has the same bound. Estimate 3 costs a further $`C a^{-2}\lambda^{-1}`$ to obtain $`z_0,t_0`$. The parameter input instead costs $`C a^{-2}\lambda^{-1}`$ after using its no-loss bound in Section 4. By (12) the scalar change $`\sigma`$ costs at most $`C a^{-2}\lambda^{-4}R_0`$. Thus $`r,d,t,\nu`$ after combining the two solutions cost at most $`C a^{-4}\lambda^{-5}R_0`$. The remaining mean-zero difference in (8) costs a further $`C\lambda^{-2}`$. These bounds control $`Y`$ and the changes in (5). Ten derivatives cost at most another $`C\lambda^{-10}`$, within (13).

The omitted linear errors are $`G\cdot Y`$ in value, and terms bounded by $`C\|G'\|(|\xi|+|r|+|d|)`$ in gradient by (1), (7) and the transverse equations. Here and below pointwise norms of analytic vectors mean ordinary absolute component bounds. The basis $`(\zeta,N_3,e)`$ stays invertible. If the changes do not have the required parities, average them with their reflection as in [the finite recursion](WAVES.md#3-approximation-through-any-fixed-finite-order). Linearizing at symmetric data commutes with the reflections, so the same error bounds in norm hold for the averaged step. In particular no equation for $`\pi`$ at a nonsymmetric iterate is needed.

The value and gradient as computed from the chart on the curve are smooth rational expressions in bounded variables, shifted values and first derivatives, with the frame determinant bounded away from zero. The trigonometric polynomials in the leading chart are fixed. Thus for changes small in (13) the remaining Taylor errors are at most a constant times the square of the bound in (13). Combining with the omitted linear errors and a Cauchy estimate for $`G'`$ gives, with slack,
```math
                       R_{\rm new}\le C a^{-8}\lambda^{-64}R_0^2 \qquad\text{(14)}
```
on width $`s-\lambda`$.

## 6. Iteration

Take the fixed finite recursion of [Section 3](WAVES.md#3-approximation-through-any-fixed-finite-order) through order 500. This number only covers the deliberately loose bounds above. The initial residual on width $`a^4`$ is $`O(a^{501})`$. Keep a margin of one additional unit in the constants for the orders (5) of that file through ten derivatives. Let $`\lambda_j=a^4 2^{-j-2}`$ at step $`j=0,1,\ldots`$, starting at width $`a^4`$. With $`R_j`$ the residual there, a fixed sufficiently large $`C_4`$ makes
```math
              R_{j+1}\le C_4 a^{-264}2^{64j} R_j^2 .
```
Consequently $`b_j=C_4 a^{-264}2^{64(j+1)}R_j`$ satisfies $`b_{j+1}\le b_j^2`$ with $`b_0=O(a^{237})`$. For sufficiently small $`a`$ this guarantees that all changes (13) are small and sum to $`o(a^3)`$ through ten derivatives on the successive strips. Indeed their bounds are $`C a^{-124}2^{30j}R_j`$. This verifies the margin and closes the induction.

The limit on the strip of width $`a^4/2`$ is analytic, real on the real axis, and satisfies (4) in the preceding file with all stated orders and parities. Its $`U`$ is $`C^1`$ close to $`\sin\theta`$, so the chart and embedded curve used there are valid. This proves the convergence assertion. The global sign is checked separately in [Sections 4–5](WAVES.md#4-the-sign-and-equality-set-in-a-bounded-region). $`\square`$
