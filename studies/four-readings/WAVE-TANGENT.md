# Varying a reflection angle invisibly to first order in five readings

[Exact law](FIVE.md) · [Extrapolation](WAVE-HORIZON.md)

Fix the small-amplitude law in [the binary theorem](FIVE.md), taking $`a>0`$ sufficiently small. In this file the asymptotics are for $`a\downarrow0`$. For every such fixed $`a`$ we will construct a smooth one-parameter family through its equilibrium source,

- with reflection step $`\omega+t`$ in place of $`\omega`$,
- with five-bit TV error $`O(t^2)`$,
- with some six-bit probability having nonzero first derivative at zero.

All constants for the final family are allowed to depend on $`a`$.

## 1. Parameters and moment coordinates

Work with a fair independent initial bit, an odd function $`x`$ on the angle circle, sign probabilities $`(1+s x(\theta))/2`$ for $`s=\pm1`$, and reflections $`-\theta-s\omega`$. At the reference law $`x=a U`$. Use $`\langle\cdot\rangle`$ for the average in the stationary angle density $`\pi`$, $`\int`$ for uniform average. At fixed $`\omega`$ any small odd analytic perturbation of $`x`$ works, taking $`\pi`$ by [the difference equation (5)](FIVE.md#4-a-source-attaining-the-bound). For each fixed $`a`$ the dependence on the perturbation coefficients is smooth by logarithms, Fourier division and normalization. The estimates on Fourier division with a fixed loss of derivatives in [Section 5 of the wave construction](WAVES-NEWTON.md#5-analytic-control-through-one-step) also apply in real $`C^j`$ norms.

Write $`P`$ for the transition on angles. For odd functions $`v`$ introduce
```math
   C v=(v_++v_-)/2,\qquad D v=(v_+-v_-)/2,\qquad
                 P v=-C v-x D v .
```
The subscripts on functions denote shifts by $`\pm\omega`$. Put $`c=\cos\omega`$, $`w=\sin\omega`$ and keep this $`c`$ fixed in the moment tests, even when the actual step is perturbed. Set
```math
 \begin{split}
       z&=(P+c)x,\qquad M=\langle x^2\rangle,\qquad
       N=\langle x z\rangle,\qquad V=\langle z^2\rangle,
       \\ L_j&=c-\cos(j\omega),\qquad
       J=\langle z(P+c-L_2)z\rangle .
 \end{split}                                                     \qquad\text{(1)}
```
The first three moments are invertible linear combinations of the correlations of signs at lags one through three. Indeed the correlation at lag $`l\ge1`$ is $`\langle x P^{l-1}x\rangle`$ by reversal. Accordingly $`J`$ uses at most six bits.

The five-bit law is fixed by $`M,N,V`$ and the expectation of the product of four consecutive signs. The initial color is independent and fair. Odd sign moments vanish by reflection of the initial angle and negation of all the signs. This leaves just the pair moments and the fourfold one. The latter is $`\mathbb E h^2`$ in the notation of [the five-bit statistic](FIVE.md#2-the-statistic-available-at-five), by conditioning at the center. Its coefficient $`-(1-2\rho)`$ in that statistic is nonzero. At the reference law the derivative of the statistic in **every** smooth two-sided equilibrium family vanishes by global minimality. Hence making the first derivatives of $`M,N,V`$ zero suffices.

## 2. The first harmonics

Write $`s_j=\sin(j\theta)`$, $`b_j=\cos(j\theta)`$ in this file, and $`s=s_1`$. The [wave construction](WAVES.md#3-approximation-through-any-fixed-finite-order) gives
```math
              x=a s+a^3 v+O(a^4)
```
in $`C^{10}`$ for a fixed odd trigonometric polynomial $`v`$. For the same expansion it suffices that the final Newton correction is smaller than the displayed remainder, as it is by [the convergence estimates](WAVES-NEWTON.md#6-iteration). We need only $`v_3=2\int v s_3`$. The logarithmic equation for $`\pi`$ gives
```math
      \pi=1-a\cot(\omega/2)b_1+O(a^2),\qquad
      \partial_j\pi=-\cot(j\omega/2)b_j+O(a),
                                                                    \qquad\text{(2)}
```
where $`\partial_j`$ denotes the variation $`x\mapsto x+t s_j`$. Indeed at zero the difference of the log density at $`\theta+\omega`$ and $`\theta`$ has derivative $`s_j(\theta)+s_j(\theta+\omega)`$, and the mean perturbation of the density is zero.

One can find $`v_3`$ directly from stationarity of the observed statistic. For any odd perturbation at this same frequency the two neighbor predictions are $`-x_+`$ and $`-x_-`$. Thus [identity (2)](FIVE.md#2-the-statistic-available-at-five) reduces the statistic to
```math
          \left\langle(1-x^2)((C+\rho)x)^2+\rho^2 x^4-a^2B x^2\right\rangle.
```
Use $`\rho=-c+O(a^2)`$. The order $`a^3`$ term in its derivative in direction $`s_3`$ must vanish. The density derivative multiplies $`O(a^4)`$, and the fundamental frequency is orthogonal to $`s_3`$. Therefore
```math
           0=L_3^2 v_3+4c^2\int s^3 s_3=L_3^2 v_3-c^2/2,\qquad
                               v_3=1/(32w^4).                   \qquad\text{(3)}
```

## 3. Three directions of weight change

For columns $`j=1,2,3`$ divide $`\partial_j`$ of the vector $`(M,N,V,J)`$ by $`a^j`$. In the first column the first entry tends to one and the other entries tend to zero. The first entries of columns two and three stay bounded. In the last three rows of those two columns the limits, in order, are
```math
       (N_2,V_2,0),\qquad (N_3,V_3,J_3),
```
with
```math
\begin{split}
  N_2&=-3w/4,\qquad V_2=-w L_2/2,
  \\ N_3&=L_3 v_3+\big(3(1+c)-w\cot(3\omega/2)\big)/8,
  \\ V_3&=L_3^2 v_3+\big(L_3(1+c)+w(w-\sin(3\omega))\big)/4,
  \\ J_3&= L_3\big((L_3-L_2)L_3 v_3+w\sin(2\omega)/4\big).
\end{split}                                                       \qquad\text{(4)}
```
Here and in (3), subscripts on scalar limits distinguish them from the functions in (1).

For verification use $`z=-a^2 w s b_1+a^3(c-C)v+O(a^4)`$ and (2). At the actual $`x`$,
```math
\begin{split}
 \partial_j M&=2\langle x s_j\rangle+\int x^2\partial_j\pi,
 \\ \partial_j N&=\langle(2z-x D x)s_j\rangle+\int x z\partial_j\pi,
 \\ \partial_j V&=2\langle z(L_j s_j-s_j D x-x D s_j)\rangle
                                         +\int z^2\partial_j\pi.
\end{split}
```
The second identity uses self-adjointness of $`P`$ in the unperturbed density. In the third column the contributing products include $`\int s b_1^2 s_3=1/8`$ and $`\int s^2 b_1 b_3=-1/8`$. For $`J`$ the operator and density derivatives multiplying two copies of $`z`$ are $`O(a^4)`$. The order $`a^2`$ term of $`(P+c-L_2)z`$ vanishes, and its order $`a^3`$ term is
```math
               (c-C-L_2)(c-C)v+s\,w\sin(2\omega)b_2/2.
```
Pairing with $`2L_3 s_3`$ proves the last formula of (4).

Using $`L_3=4cw^2`$, (3) and elementary multiple-angle formulas,
```math
 \begin{split}
 V_3-\frac{2L_2}3 N_3
     &=-\frac{(2c+1)^2(2c^2-c-2)}{12(c+1)},
 \\ J_3&=\frac{c^2(c-1)(4c^3-6c-3)}2 .
 \end{split}                                                     \qquad\text{(5)}
```
Both numbers are nonzero for $`-1/4<c<0`$. Since $`V_2/N_2=2L_2/3`$, the first three rows have rank three for small $`a`$.

## 4. Moving the step

It is unnecessary to solve an irrational rotation equation at nearby frequencies. For an even density and odd prediction at frequency $`\omega`$ write the two stationary outgoing masses as functions of angle
```math
                    W_s(\theta)=\pi(\theta)(1+s x(\theta))/2 .
```
They integrate jointly to one and $`W_s`$ is invariant under $`\theta\mapsto-\theta-s\omega`$. For the new angle step $`\omega+t`$ simply use
```math
            W_{s,t}(\theta)=W_s(\theta+s t/2),\qquad
    \pi_t=W_{+,t}+W_{-,t},\qquad x_t=(W_{+,t}-W_{-,t})/\pi_t.
```
These weights are symmetric on the new edges and give a smooth family, still even in density and odd in prediction. At the reference law both the density and prediction changes per unit $`t`$ are $`O(a)`$ by (2) and the bounds on $`x`$. The change of $`P`$ itself, applied to $`x`$ at fixed input function, is $`a w s_1+O(a^2)`$ per unit $`t`$ by the derivative of $`-C`$ and the small drift term. The step derivative of $`(M,N,V,J)`$ divided by $`a^2`$ therefore has bounded first entry and last three entries tending to $`(w/2,0,0)`$. In $`N`$ the change from varying the input $`x`$ pairs with $`z=O(a^2)`$ by self-adjointness.

Append this column to the three above. The last three entries of the new column together with the last three entries of columns two and three are independent, since $`w,V_2,J_3`$ are nonzero. Expansion in the first column gives rank four for sufficiently small $`a`$. With the rank-three conclusion in Section 3, choose a linear combination of the three weight variations to add to a step change of unit speed. It kills the derivatives of $`M,N,V`$ while leaving the derivative of $`J`$ nonzero. Realize the family by first adding those three sine perturbations to $`x`$ at the fixed frequency with their coefficients multiplied by $`t`$, then applying the weight translation above. This stays positive on a neighborhood of zero at each fixed $`a`$.

The five-bit derivative vanishes by Section 1, giving TV error $`O(t^2)`$ by smoothness. A six-bit probability derivative is nonzero by the definition of $`J`$. $`\square`$
