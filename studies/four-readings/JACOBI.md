# Two weighted reflections near constant coefficients

[The binary six-reading result](SIX.md)

Angles in this proof are in radians. Set $`\beta=2\pi\sqrt2/100<1/10`$. For $`|t|\le1`$ use
```math
    a_t(\theta)=\sqrt{1+t\cos(\theta+\beta/2)},\qquad
    H_t f(\theta)=a_t(\theta)f(\theta+\beta)
                       +a_t(\theta-\beta) f(\theta-\beta).
```
The operator is self-adjoint on normalized Lebesgue measure on the circle. On even functions each shift of the argument can also be read as a reflection. Write $`L(t)`$ for the upper end of its spectrum.

**Lemma.** For all sufficiently small $`|t|`$, $`H_t`$ has a strictly positive even real analytic eigenfunction $`h_t`$ with eigenvalue $`L(t)`$, both depending analytically on $`t`$ near zero, with $`h_0=1`$ and $`L(0)=2`$. The function $`L(t)`$ is strictly increasing for sufficiently small $`t>0`$. For every $`0\le t\le1`$ one has
```math
                              L(t)\ge2+t^2/20 .                   \qquad\text{(1)}
```
In particular, for every sufficiently small $`\delta>0`$, **all** $`t\in(\delta,1]`$ have $`L(t)>L(\delta)`$.

## 1. Constructing an actual eigenfunction

The top of $`H_0`$ has arbitrarily close neighboring Fourier eigenvalues, so we give the convergence argument. Write $`u_\pm(\theta)=u(\theta\pm\beta)`$, $`\langle u\rangle`$ for mean, and work with complex Fourier series in the algebra norm
```math
                 \|u\|_s=\sum_{k\in\mathbb Z}|u_k|\exp(s|k|).
```
Both differences $`u_+-u`$ and $`u-u_-`$ have a unique mean-zero inverse on mean-zero inputs, with cost at most $`C/\eta`$ from width $`s`$ to $`s-\eta>0`$. Indeed $`|\exp(\mathrm i k\beta)-1|\ge c/|k|`$ for $`k\ne0`$. To see this take a nearest integer $`m`$ to $`k\sqrt2/100`$ and factor the nonzero integer $`2k^2-10000m^2`$. The inverse bound follows from $`\sup_{n\ge1}n e^{-\eta n}\le1/\eta`$.

For complex $`t`$ close to zero take the square root by its power series near one in the width-one norm. Begin with $`h=1`$, $`E=2`$. For an even approximation $`h`$ close to one and residual $`r=H_t h-Eh`$, put
```math
  v=\frac{\langle hr\rangle}{\langle h^2\rangle},\qquad
  w=a_t h h_+,\qquad
  F=v h^2-hr .
```
Solve for a mean-zero $`u`$ by
```math
                    w(u_+-u)-[w(u_+-u)]_-=F .                   \qquad\text{(2)}
```
In fact solve $`B-B_-=F`$ with mean zero, choose
```math
                  b=-\frac{\langle B/w\rangle}{\langle 1/w\rangle},
```
then solve $`u_+-u=(B+b)/w`$ with mean zero. All divisions are bounded by the algebra property and a geometric series while $`\|h-1\|_s`$ and $`|t|`$ stay small. This gives uniqueness. The left operator in (2) commutes with reflection $`\theta\mapsto-\theta`$ since $`w(-\theta)=w(\theta-\beta)`$. The right side is even, hence $`u`$ is even as well.

Update $`h'=h(1+u)`$ and $`E'=E+v`$. Multiplying the new residual by $`h`$ and expanding gives exactly
```math
          h(H_t h'-E'h')=(hr-vh^2)u .
```
Here (2) cancels the first-order terms. Write $`d=\|r\|_s`$. Using half of a width loss $`\eta`$ for each inverse gives
```math
       |v|\le C d,\qquad
       \|h'-h\|_{s-\eta}\le C\eta^{-2}d,\qquad
       \|H_t h'-E'h'\|_{s-\eta}\le C\eta^{-2} d^2.
```
Take successive losses $`2^{-j-2}`$ for $`j=0,1,\ldots`$, starting at width one. For some fixed $`A`$ the residuals satisfy $`d_{j+1}\le A4^j d_j^2`$ and the changes in $`h,E`$ cost at most $`A4^j d_j`$. Thus $`A4^{j+1}d_j`$ at least squares down at each step, in the sense that the next term is bounded above by the square of the current one. Since $`d_0=O(|t|)`$, take the initial disk small enough that the sum of the changes stays in the assumed neighborhood and converges uniformly. This proves the induction, convergence in width $`1/2`$, and analytic dependence by uniform convergence on a complex disk. For real $`t`$ all iterates are real and the limit is strictly positive.

The eigenvalue is the upper spectral edge. For real functions, with $`h=h_t`$ and $`f=h u`$,
```math
         E\langle f^2\rangle-\langle f H_t f\rangle
                    =\langle a_t h h_+ (u_+-u)^2\rangle\ge0 .    \qquad\text{(3)}
```
This follows by expanding and using $`H_t h=E h`$. Bounded positive $`h`$ with bounded inverse allows all $`L^2`$ inputs. Complex functions follow by real and imaginary parts.

## 2. A uniform test away from zero

Use $`f(\theta)=1+t\cos\theta`$. With $`b=\beta/2`$, $`c=\cos b`$, $`s=\sin b`$, and $`X=\cos(\theta+b)`$,
```math
 \langle f^2\rangle=1+t^2/2,\qquad
 f f_+=1+2tcX+t^2(X^2-s^2).
```
For $`|x|\le1`$, $`\sqrt{1+x}\ge 1+x/2-x^2/2`$, by rationalizing the remainder. Multiply by $`f f_+\ge0`$ and use $`\langle X^2\rangle=1/2`$, $`\langle X^4\rangle=3/8`$. This yields
```math
 \langle a_t f f_+\rangle-\langle f^2\rangle
 \ \ge\ t^2(c/2-1/4-s^2)-t^4(3/16-s^2/4)
 \ \ge\ t^2/20 .
```
The last inequality uses $`b<1/20`$. Since $`\langle f H_t f\rangle=2\langle a_t f f_+\rangle`$ and $`\langle f^2\rangle\le3/2`$, we obtain (1).

Translation by $`\pi`$ exchanges $`t`$ and $`-t`$, so $`L`$ is even. Its analytic expansion at zero and (1) give a strictly positive quadratic coefficient. Hence it increases on some $`[0,t_0]`$. For sufficiently small positive $`\delta<t_0`$, $`L(\delta)<2+t_0^2/20`$. Apply (1) above $`t_0`$ to finish the lemma. $`\square`$

## 3. Method

The operator unfolded on $`\theta+n\beta`$ is a quasiperiodic Jacobi operator with variable off-diagonal coefficients. Positive almost-periodic ground states and perturbative constructions have a substantial literature. See [Liang, Wang and Zhou, introduction](https://arxiv.org/pdf/2203.14174#page=2) for comparisons between the self-adjoint Schrödinger and non-self-adjoint Jacobi settings. Here we proved the particular statement needed for the two reflections directly by solving two difference equations per iteration. We claim no general ground-state theorem. The uniform comparison up to $`t=1`$ serves to exclude all larger admissible radii in the observation problem.
