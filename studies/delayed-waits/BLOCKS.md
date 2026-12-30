# A polynomial with both the degree and width under control

[Tradeoff and lower bound](DEGREE.md) · [Overview](README.md)

We prove (2) of the tradeoff. The main issue is that truncating an exponential far enough to preserve its zero-free disk can use too many degrees. Here every factor has its roots on or outside the circle *before* we ask about signs of the product.

## 1. Plan and variables

Use a binomial $`(1+z)^B`$ and factors in $`Y=z^L`$ for a large integer $`L`$. The binomial supplies the bulk of the mean and the degree. A factor with a negative middle coefficient cancels almost all of the variance. Additional factors in $`Y`$ keep the maximum of the modulus on every circle at the positive real point. Taking one large **fixed** integer power will give positive coefficients all the way to both ends.

Let $`m`$ be a sufficiently large power of two and $`U=m^3`$. We construct

```math
              P_0(z)=(1+z)^B R_-(z^L)R_+(z^L).                       \qquad\text{(1)}
```

Normalization is postponed. Work in the coordinate $`t+i y=L\log z`$ with $`|y|\le\pi L`$. For a factor or product $`H`$ in this coordinate define

```math
 \Delta_H(t,y)=\log H(t)-\log |H(t+i y)|,\qquad
 V_H(t)=(\log H(t))'' .
```

Here $`H(t)`$ denotes evaluation with $`z=e^{t/L}`$, $`Y=e^t`$, and will be strictly positive for real $`t`$. Allow $`+\infty`$ in the angular difference at a complex zero. Denote these quantities for $`P_0`$ by $`\Delta,V`$. For $`R_\pm`$ use subscripts $`\pm`$.

All constants will be independent of $`L,m`$. We specify the factors, prove the estimates and then fit the mean and degree. In Sections 2–6 the free integers in (1) are only required to satisfy

```math
  \frac{U}{8\nu}\le q_1\le\frac{16U}{\nu},\qquad
  \frac{U}{16}\le\frac B{4L^2}\le 18 U,\qquad
  \frac{A_0U}{2m}\le V(0)\le \frac{2A_0U}{m},                           \qquad\text{(2)}
```

with $`\nu,q_1`$ defined below and $`A_0`$ a sufficiently large fixed constant selected in Section 4. Section 7 chooses them simultaneously.

## 2. Where the negative variance comes from

Fix a small absolute $`b>0`$ and let

```math
      H_0(w)=1-bw+b^2w^2,\qquad
      \nu=-\left.\frac{d^2}{dt^2}\log H_0(e^t)\right|_{t=0}>0 .
```

The two roots have modulus $`1/b`$. For $`j=2,4,\ldots,m`$ take $`q_j=\lceil(m/j)^{5/2}\rceil`$ and set

```math
                    R_-(Y)=\prod_{j=1,2,4,\ldots,m} H_0(Y^j)^{q_j}.
```

Important bounds are

```math
 \sum_j q_j j^3\le C U,\qquad
 \sum_{j\ge2} q_j j^2\le C U/\sqrt m,\qquad
         V_-(0)=-\nu\sum_j q_j j^2 .                            \qquad\text{(3)}
```

The first two are geometric sums. The factor at degree one supplies a fixed fraction of $`U`$ in the last expression.

We detail estimates for a single factor. Write $`h(w)=1-w+w^2`$ and
$`v(a)=-(s\partial_s)^2\log h(s)|_{s=a}`$ for $`0<a\le b`$. For small fixed $`b`$, $`v(a)=a+O(a^2)`$ and $`a v'(a)/v(a)\ge1/2`$. Moreover for every real $`u`$

```math
 \log h(a)-\log|h(a e^{iu})|
       \ \ge\ -\tfrac12 v(a)u^2+c a u^2\min(1,u^2).            \qquad\text{(4)}
```

Indeed $`\log h(w)=-w+\sum_{k\ge2} c_k w^k`$ near zero and $`\sum_{k\ge2}|c_k| k^4 a^k=O(a^2)`$. The first term after subtracting its quadratic is $`a(u^2/2-1+\cos u)\ge c a u^2\min(1,u^2)`$. The other remainders are bounded by $`C a^2 u^2\min(1,u^2)`$, proving (4).

For $`a=b e^s`$ with arbitrary $`s\ge0`$ the same angular difference is at least $`-C\min(1,u^2)`$, and its difference from the angular expression at $`s=0`$ is bounded **below** by $`-C s u^2`$. For the first assertion, $`h(a)\ge c(1+a^2)`$ and $`|h(ae^{iu})|^2-h(a)^2\le C(1+a^2)^2\min(1,u^2)`$ by expansion. For the second use the first when $`s\ge1`$, and differentiate the convergent logarithm series for $`0\le s\le1`$, taking $`b e`$ small. If $`s`$ is large the lower bound improves to $`-C_b e^{-s}u^2`$ by writing $`h(w)=w^2 h(1/w)`$.

In particular, for $`|y|\le\pi`$, (4) at $`t=0`$ gives

```math
 \Delta_-(0,y)\ge \tfrac12 V_-(0)y^2+
       c U y^2\left(y^2+\mathbf1_{\{|y|\ge1/m\}}\sqrt{|y|/m}\right).  \qquad\text{(5)}
```

Use $`j=1`$ for the first gain. For $`1/m\le|y|\le1/2`$ take a dyadic $`j`$ with $`1\le j|y|\le2`$, giving $`q_j j^2/U\ge1/\sqrt{mj}`$. For larger $`|y|`$ the first gain suffices, after reducing constants. The estimates for $`s\ge0`$ and (3) give

```math
          \Delta_-(t,y)\ge\Delta_-(0,y)-C U t y^2\quad(t\ge0).       \qquad\text{(6)}
```

For $`t\le0`$ the negative quadratic coefficient in (4) for index $`j`$ shrinks by at least the factor $`e^{jt/2}`$, since $`v(b e^{jt})\le \nu e^{jt/2}`$. The positive gain for $`j=1`$ retains a fixed fraction on $`-1\le t\le0`$.

We will also use that the third derivative of $`\log h(a e^{iu})`$ in the log coordinate has absolute value bounded by a constant when $`|u|\le c_1`$ for some fixed $`c_1>0`$, uniformly for $`a>0`$. The roots have arguments $`\pm\pi/3`$, and the bound follows by compactness and the expansions at zero and infinity. This bound is $`O(a)`$ at zero and $`O(1/a)`$ at infinity. The same estimates hold for the second derivative.

## 3. Positive factors that become effective at different radii

Take dyadic $`v=1/m,2/m,\ldots,1/2`$. Define

```math
 \begin{aligned}
   s_v&=mv,\quad R_v=\min\{s_v,v^{-1/2}\},\quad D_v=vR_v,\quad
        w_v=\min\{s_v,1/v\},\\
   K_v&=K_0+40\log w_v,\qquad j_v=\lceil K_v/v\rceil,\qquad
        \epsilon_v=e^{-K_v/2},\\
   l_v&=\left\lceil C_* U v^3 R_v^2\right\rceil,\qquad
   A_v(Y)=1+\frac{\epsilon_v}{j_v}\sum_{j=j_v}^{2j_v-1}Y^j,\qquad
   R_+(Y)=\prod_v A_v(Y)^{l_v}.
 \end{aligned}                                                    \qquad\text{(7)}
```

First choose $`C_*\ge1`$ large, then $`K_0`$ large. All roots of the $`A_v`$ lie outside the closed unit disk by the triangle inequality. The degree of $`R_+`$ is $`O(U)`$ since $`l_v\le 2 C_* U v^3 R_v^2`$, $`R_v^2\le1/v`$, and $`\sum_v v(K_0+40\log(1/v))=O_{K_0}(1)`$. By (3) the same degree bound holds for $`R_-`$.

We give the estimates needed for the blocks. Write $`\Delta_v,V_v`$ for **one copy** of $`A_v`$ in log coordinate and let $`\delta>0`$ be as small a fixed constant as desired by increasing $`K_0`$ after $`C_*`$.

**Near the unit circle.** For $`t\le v/8`$, the nonconstant terms have sum at $`Y=e^t`$ at most $`C e^{-K_v/4}`$. The logarithm series is absolutely convergent, and its derivatives of orders $`k=1,2,3,4`$ in the log coordinate, even on vertical lines there, are bounded by $`C_k j_v^k e^{-K_v/4}`$. This follows by bounding degree by $`2p j_v`$ in the $`p`$-th power of the nonconstant part. We have

```math
 \begin{aligned}
 \sum_v l_v j_v^3 e^{-K_v/4}&\le\delta U,\\
 \sum_v l_v j_v^2 e^{-K_v/4}\min(1,j_v^2 y^2)
       &\le \delta U(1/m+y^2).                                  \qquad\text{(8)}
 \end{aligned}
```

In the first line sum $`C C_* R_v^2 K_v^3 e^{-K_v/4}`$ after division by $`U`$, using $`R_v\le w_v`$ and at most two dyadic scales per value of $`w_v`$. In the second line the summand divided by $`U`$ is at most $`C C_* v R_v^2 K_v^4 e^{-K_v/4}\min(1,y^2/v^2)`$. Where $`w_v=mv`$ use $`v=w_v/m`$ and the bound one for the minimum. Otherwise use $`v=1/w_v`$ and the bound $`y^2/v^2`$. These sums decay to zero with $`K_0`$ in the stated units.

By Taylor's formula at $`t=0`$, then integration of the third derivative in $`t`$ for $`t\le v/8`$, and nonnegativity of every $`\Delta_v`$ elsewhere, this gives for all $`t`$

```math
 \Delta_+(t,y)\ge \tfrac12 V_+(0)y^2
     -C\delta U y^2(1/m+y^2+|t|)
        +\sum_{v\le8t} l_v \Delta_v(t,y).                         \qquad\text{(9)}
```

For clarity, at zero use the smaller of the second and fourth derivative bounds for the angular remainder. For $`t\ge v/8`$ charge the whole missing $`V_v(0)y^2/2`$ to $`C l_v j_v^3 e^{-K_v/4}|t|y^2`$ per block since $`j_v t\ge1/8`$. This leaves the last sum intact. Also $`0\le V_+(0)\le C\delta U`$.

**Beyond activation.** At $`t\ge v`$, the probability with weights proportional to the terms of $`A_v(e^t)`$ gives the nonzero degrees mass at least $`1/2`$. Conditional on a nonzero degree the weights, counting down from $`2j_v-1`$, are geometric with ratio $`e^{-t}`$ on $`0,\ldots,j_v-1`$. For $`v\le t\le 1`$ this gives

```math
 \Delta_v(t,y)\ge c\min(1,(y/t)^2)\quad(|y|\le\pi),\qquad
             c/t^2\le V_v(t)\le C/t^2.                            \qquad\text{(10)}
```

Indeed each of the top $`\lfloor 1/t\rfloor+1`$ weights is at least $`c t`$. Thus the law contains a fixed fraction of a uniform law on that interval. The loss of modulus of its characteristic function is at least $`c\min(1,(y/t)^2)`$ by the geometric sum estimate in [the interpolation proof](INTERPOLATION.md#4-why-the-correction-does-not-spoil-the-sign), valid also for bounded lengths by compactness. Use $`-\log x\ge1-x`$. For the upper bound on variance, moments about the highest degree through order three are at most $`C_k t^{-k}`$ by the geometric tail. The atom at zero costs at most $`(2j_v)^k e^{-j_v t+K_v/2}\le C_k t^{-k}`$. The same argument gives the absolute centered third moment bound $`C/t^3`$.

For $`1\le t\le T`$ with fixed $`T`$, the top two weights are each bounded below by $`c_T>0`$ and the absolute moments about the top through order three are bounded by $`C_T`$. For $`t\ge T\ge1`$ these positive-order absolute moments are $`O(e^{-t})`$. For the last assertion use the geometric tail and $`K_v\le j_v t/2`$ for $`t\ge1`$, with $`j_v`$ large. Thus $`\Delta_v(t,y)\ge c_T y^2`$ on $`1\le t\le T`$, $`|y|\le\pi`$.

For $`v/8\le t<v`$ we will only need the support bound $`2j_v`$ for its diameter, giving $`V_v(t)\le4j_v^2`$. The third absolute centered moment is at most $`2j_v V_v(t)`$. For $`|y|\le c/j_v`$ the angular difference is at least $`c V_v(t)y^2`$ by squaring the modulus and applying $`1-\cos u\ge c u^2`$ to all differences of degrees.

## 4. Global modulus estimates

The binomial's contribution is

```math
 \Delta_B(t,y)=-\tfrac B2\log\left(1-
          \frac{2e^{t/L}}{(1+e^{t/L})^2}(1-\cos(y/L))\right).
```

In particular

```math
 \Delta_B(t,y)\ge
    \frac B{8 L^2} e^{-|t|/L} y^2(1-C y^2/L^2)
                                     \quad(|y|\le\pi),          \qquad\text{(11)}
```

since $`4e^x/(1+e^x)^2\ge e^{-|x|}`$. On the full interval $`|y|\le\pi L`$ a lower bound is $`c U e^{-|t|/L}y^2`$. Its second and third log derivatives on $`|y|\le1`$ cost at most $`C U e^{-|t|/L}`$ from the explicit binomial, with an extra $`1/L`$ for the third.

Fix $`L`$ above a sufficiently large absolute lower bound. The choices below use only (2) for its parameters. Take $`\delta`$ small in (8)–(9). First work on $`|y|\le\pi`$.

For $`-1\le t\le0`$, combine (4), (9) and (11). The gain in the negative quadratic contribution from $`j=1`$ is at least $`c U |t| y^2`$, and the positive remainder in (4) for $`j=1`$ is at least $`c U y^4`$. All other negative quadratics shrink as well. The losses in (11) are at most $`C U y^2(|t|/L+y^2/L^2)`$ relative to the quadratic at zero. Thus (2) gives

```math
                 \Delta(t,y)\ge c U (1/m+|t|)y^2.               \qquad\text{(12)}
```

For $`t\le-1`$, use $`|V_-(0)|\le B/(4L^2)+C\delta U`$ and the factor $`e^{t/2}`$ for its remaining negative quadratic. Since $`e^{t/2}/e^{t/L}`$ is uniformly below one, the binomial dominates, with $`\Delta_+\ge0`$. Likewise for $`t\ge T`$ with some sufficiently large fixed $`T`$, (3) and the improved large-$`s`$ bound after (4) give $`\Delta_-\ge-C_b U e^{-t}y^2`$. Thus

```math
           \Delta(t,y)\ge c U e^{-|t|/L} y^2
                               \qquad(t\le-1\ \text{or}\ t\ge T).    \qquad\text{(13)}
```

For $`0\le t\le1`$, (2), (5), (6), (9), (11) imply

```math
 \Delta(t,y)\ge U y^2
       \left[c(A_0/m+y^2+\sqrt{|y|/m})-C t\right]
                  +\sum_{v\le8t}l_v\Delta_v(t,y).                  \qquad\text{(14)}
```

The missing square root below $`1/m`$ in (5) costs only a constant factor in the $`1/m`$ term. We claim

```math
      \Delta(t,y)\ge c U(1/m+t)y^2+
                        \tfrac12\sum_{v\le8t}l_v\Delta_v(t,y)
                                      \qquad (0\le t\le T).       \qquad\text{(15)}
```

Here are details of the scale selection. In (14) the constants $`c,C`$ can be fixed independently of $`A_0\ge1`$ under (2). Choose $`A_0`$ so large that (14) gives (15) for $`0\le t\le1/m`$. On $`1/m\le t\le1`$, whenever the bracket in (14) is smaller than $`c(1/m+t)/2`$, both $`y^2\le C' t`$ and $`\sqrt{|y|/m}\le C't`$ hold. Thus $`|y|\le C''\min(\sqrt t,mt^2)`$. Take $`v\le t\le2v`$ in (7). The bound is $`|y|\le C'''D_v`$, and (10) yields

```math
  l_v\Delta_v(t,y)\ge c C_* U v D_v^2 \min(1,(y/t)^2)
                            \ge c' C_* U t y^2
```

there, since $`D_v\ge v`$. This covers the deficit with half the block by increasing $`C_*`$. For $`1\le t\le T`$ the bound $`\Delta_-\ge-C U y^2`$ and the block $`v=1/2`$ alone give (15) by the same choice, keeping half the positive blocks by their nonnegativity.

All choices can be made in order. The constants in (12)–(14), $`T`$, $`A_0`$ are fixed using (2) and an absolute required smallness of $`\delta`$. Then choose $`C_*`$, then $`K_0`$ to achieve that smallness, then take $`m`$ sufficiently large. No choice requires a bound on $`L`$ from above.

For $`\pi\le |y|\le\pi L`$ reduce $`y`$ modulo $`2\pi`$ to $`y_0\in[-\pi,\pi]`$ in $`R_\pm`$. On this range

```math
 \Delta_B(t,y)-\Delta_B(t,y_0)\ge
        c U e^{-|t|/L}(y^2-y_0^2).
```

Use the explicit logarithm and the bound $`\cos(y_0/L)-\cos(y/L)\ge c(y^2-y_0^2)/L^2`$. For $`|y|\le\pi L/2`$ this follows by integration of the sine, and above that point by $`|y_0|\le\pi`$ and large $`L`$. Thus the first terms in (12), (13), (15) give global quadratic lower bounds with the same respective scales, reducing constants as necessary.

## 5. The local saddle, including at a change of scale

Write $`G(t)=\log P_0(e^{t/L})`$. In each local estimate use the branch continuing from the positive real point. Put $`d_t=1/m+|t|`$ on $`[-1,T]`$.

For $`t\le-1`$ or $`t\ge T`$,

```math
 V(t)\asymp U e^{-|t|/L},\qquad
 \sup_{|y|\le c}|G'''(t+i y)|\le C U e^{-|t|/L}.                  \qquad\text{(16)}
```

For $`-1\le t\le0`$,

```math
 V(t)\asymp U d_t,\qquad
                 \sup_{|y|\le c}|G'''(t+i y)|\le C U.             \qquad\text{(17)}
```

For (16) use (13), the bounds after (6), the binomial derivatives and (8) for negative $`t`$ with the extra decay $`e^{t j_v}`$ in the logarithm series. For large positive $`t`$, take out the highest monomial of each $`A_v`$. The remaining series is one plus terms of total modulus $`O(e^{-t})`$ whose derivatives through order three have the same bound, by the geometric tail and the estimate for the atom at zero. Increase $`T`$ if necessary before choosing $`C_*`$. For (17) use (12), (3), (8), and integrate the third derivative from zero to bound $`V(t)`$ from above.

On $`0\le t\le T`$ let

```math
    S(t)=\sum_{v\le 8t}l_v V_v(t),\quad W(t)=1+\log(1+mt),\qquad
    a_t=c_4 d_t/W(t).
```

Then

```math
 \begin{aligned}
  V(t)&\asymp U d_t+S(t),&
  S(t)&\le C U d_t(1+mt)^2 W(t)^2,\\
  \Delta(t,y)&\ge c V(t)y^2 &&(|y|\le a_t),\\
  |G'''(t+i y)|&\le C\left(U+\frac{W(t)}{d_t}S(t)\right)
                                                 &&(|y|\le a_t).       \qquad\text{(18)}
 \end{aligned}
```

For the first lower bound take $`y\to0`$ in (15). The binomial and negative factors have bounded third derivative on the real axis in units of $`U`$, by (3). The same holds up to $`t`$ for all terms with $`v>8t`$ by (8). Removing the remaining positive terms at zero can only lower the variance there. Integrating gives the first upper bound. For the second bound use $`V_v\le4j_v^2`$, $`l_v\le C U m^2 v^5`$, $`j_v\le C W(t)/v`$ for $`v\le8t`$. Sum the geometric series in $`v^3`$.

We justify the last two lines. For the negative terms $`jt`$ bounded by a sufficiently large constant implies $`j d_t\le C`$ since $`j\le m`$. Choose $`c_4`$ small and use the sector bound after (6). Above that cutoff use the expansion at infinity at every angle. For $`v>8t`$ the analytic bound (8) applies. For $`v\le8t`$ we have $`t\ge 1/(8m)`$, hence $`d_t\le C t`$. If $`t<v\le8t`$, use the support and angle bound following (10), since $`j_v a_t\le C c_4`$. For $`v\le t`$ use (10) and the corresponding bounds up to $`T`$. Thus the last sum of (15) controls $`S(t)y^2`$ on this interval.

For the complex third derivative of an active block, center its tilted law at its expectation. In $`t<v\le8t`$ its absolute third centered moment is at most $`2j_v V_v`$, and in $`v\le t\le T`$ it is at most $`C_T V_v/t`$ by (10) and the bounds following it. Its characteristic function has modulus at least $`1/2`$ for $`|y|\le a_t`$ by the variance upper bounds and small $`c_4`$. Differentiating its logarithm three times costs at most a constant times the absolute third centered moment by Hölder's inequality. This proves (18) including existence of the local logarithm.

## 6. One common power makes all coefficients positive

There exists a fixed positive integer $`J`$ such that $`P_0^J`$ has strictly positive coefficients at every degree from zero to $`J\deg P_0`$ for every choice above. Here is the uniformity argument.

For a coefficient of index $`k`$ strictly inside this range choose the unique real $`t`$ with $`J G'(t)=k/L`$. Indeed $`G''=V>0`$ and the limits of $`G'`$ are zero and $`\deg P_0/L`$ by the nonzero constant and leading coefficients. Cauchy's formula shows that the sign is the sign of the real integral

```math
   \int_{-\pi L}^{\pi L}
     \left(\frac{P_0(e^{(t+i y)/L})}{P_0(e^{t/L})}\right)^J
                    e^{-iky/L}\,dy .                            \qquad\text{(19)}
```

Put $`s=(J V(t))^{-1/2}`$. For $`-1\le t\le T`$, (17)–(18) imply that the standardized third derivative, the supremum in the corresponding local interval divided by $`\sqrt J V(t)^{3/2}`$, is $`O(J^{-1/2})`$. Indeed $`U d_t^3=(1+m|t|)^3`$ and $`W(t)/(1+mt)^{3/2}`$ is bounded. The local intervals contain $`|y|\le A s`$ for any fixed $`A`$ once $`J`$ is sufficiently large. Therefore on this interval, in the variable $`y=s u`$, the exponent is $`-u^2/2+O_A(J^{-1/2})`$.

The rest of the local interval, divided by $`s`$, has modulus of integral bounded by $`\int_{|u|\ge A}e^{-c u^2}du`$. For $`-1\le t\le0`$ the same bound extends over the whole remainder by (12), (17). For $`0\le t\le T`$ the global quadratic bound in (15) gives for $`|y|\ge a_t`$, after division by $`s`$,

```math
   C\sqrt{V(t)/(U d_t)}\exp(-c J U d_t a_t^2)
       \le C (1+mt) W(t)\exp\left(-\frac{c' J(1+mt)^3}{W(t)^2}\right).
```

This is uniformly small for large $`J`$. Choose $`A`$ large and then $`J`$ large to obtain a strictly positive integral.

In the two outer ranges of $`t`$, (13), (16) give the same argument whenever $`J U e^{-|t|/L}`$ is above a fixed large threshold. When it is below that threshold the binomial's saddle may be too broad in the $`y`$ coordinate if $`L`$ is large. We supply the endpoint argument explicitly.

For $`t\le-1`$ put $`r=e^{t/L}`$ and for $`t\ge T`$ put $`r=e^{-t/L}`$ and use the reciprocal polynomial in place of $`P_0`$, dividing by its leading coefficient. In the latter case the coefficient index becomes $`k'=J\deg P_0-k`$, and in the former set $`k'=k`$. In each case $`r\in(0,1]`$ and we use the ordinary angular coordinate $`\theta=y/L`$. From (16), integration of $`V`$ from the appropriate endpoint gives

```math
                    k'\asymp J U L^2 r.                          \qquad\text{(20)}
```

When $`J U r`$ is below the fixed threshold, $`r`$ is arbitrarily small by taking $`J`$ large enough. In the ordinary angular coordinate the third log derivative of $`P_0`$ or of its reciprocal on this entire circle is $`O(U L^2 r)`$. The binomial contributes $`O(B r)`$. For $`R_\pm`$ in the forward direction, (3) and the small-radius series give $`O(U L^3 r^L)`$, bounded by $`C U L^2 r`$. For the reciprocal, negative factors give the same bound with a constant depending on $`b`$ by the expansion at infinity. The reversed $`A_v`$ after taking out its leading monomial has the form

```math
              1+\sum_{i=1}^{j_v-1} Y^i+
                       (j_v/\epsilon_v)Y^{2j_v-1}.
```

Its nonconstant part on $`|Y|=r^L`$ and its first three log-coordinate derivatives are $`O(r^L)`$, since $`K_v\le j_v/2`$, and $`r`$ is small. Sum using $`\sum l_v=O(U)`$. The same reasoning bounds logarithmic derivatives as the nonconstant parts are small. Thus the Taylor approximation on $`|\theta|\le A/\sqrt{J L^2 V(t)}`$ has standardized remainder $`O_A((k')^{-1/2})`$. Outside, (13) controls the full integral on the same scale. This proves positivity whenever $`k'`$ is above an absolute cutoff.

For the remaining bounded indices one can increase $`J`$ once more. If $`L`$ exceeds the cutoff only the binomial contributes. Otherwise $`L`$ is bounded. In either direction normalize the constant to one. Up to any fixed degree the logarithm has coefficients bounded by $`C U`$ by the factor formulas. For a reversed positive block only $`j_v`$ up to the fixed degree can expose the term $`j_v/\epsilon_v`$, then $`K_v\le j_v/2`$ is bounded. The coefficient of $`z`$ in this logarithm is $`B\ge c U`$ since $`L\ge2`$. For fixed $`k'`$ the exponential of $`J`$ times the logarithm has coefficient $`(J B)^{k'}/k'!+O_{k'}((J U)^{k'-1})`$ for $`k'>0`$, and one for $`k'=0`$. Increasing $`J`$ proves positivity simultaneously at both ends. This proves the common power assertion.

## 7. Fitting the mean exactly

The polynomial $`(1+z)^B`$ and the signed and positive factors have no roots in the open unit disk. This property is unchanged by powers and by normalization. Now fix the common $`J`$. For a degree budget $`N\ge2n`$ put $`D=N-2n`$. If $`D\le C_0\sqrt n`$ with any fixed $`C_0`$, or if $`n`$ is bounded, a binomial of degree $`\lceil2n\rceil`$ with success probability $`n/\lceil2n\rceil`$ suffices for (2) of [the tradeoff](DEGREE.md#1-the-tradeoff). Its roots have modulus at least one.

Otherwise choose

```math
 L=\max\{L_0,\lceil C_1 n/D\rceil\},\qquad
           U=m^3\le n/(J L^2)<8U
```

with dyadic $`m`$, $`L_0`$ the required fixed lower bound, and $`C_1`$ a sufficiently large constant. Increasing $`C_0`$ and the bounded-$`n`$ cutoff after this choice ensures that $`m`$ is as large as required.

Let $`M_*,V_*`$ be the first and second derivatives at zero in $`t`$ for the log of all the factors in $`R_-R_+`$ except $`H_0(Y)^{q_1}`$. By (3), (8),

```math
          |M_*|+|V_*|\le C U(m^{-1/2}+\delta).
```

Write $`\mu_0=(\log H_0(e^t))'|_{t=0}`$. Solve for **real** $`B,q_1`$ by

```math
   B/2+L(M_*+\mu_0 q_1)=n/J,\qquad
         B/(4L^2)+V_*-\nu q_1=A_0U/m .
```

Equivalently

```math
       q_1=\frac{n/(2J L^2)-M_* /(2L)+V_*-A_0U/m}{\nu+\mu_0/(2L)} .
```

Since $`1\le n/(J L^2 U)<8`$, the dimensionless quantities $`\nu q_1/U`$ and $`B/(4L^2 U)`$ lie between $`1/4`$ and $`8`$ for large $`L_0,m`$ and small $`\delta`$. Round $`q_1`$ to a nearest integer. Recompute $`B`$ from the first equation and round it down. The variance equation changes by $`O(1)`$ and (2) holds. After the power $`J`$ the mean is below or equal to $`n`$ with deficit less than $`J/2`$. Add $`J`$ independent Bernoulli variables with common success probability that deficit divided by $`J`$. Their generating factors preserve the root restriction, and increase variance by at most $`J/4`$.

The degree excess over twice the mean is at most $`C J L U+J`$ by the degree estimates, the bounds on log derivatives at zero and cancellation of the binomial part. This is at most $`C n/L+J\le D`$ by choosing $`C_1`$ and then $`C_0`$ large. The final standard deviation satisfies

```math
             d^3\le C (J L^2 U/m)^{3/2}
                        \le C' nL\le C''\max(n,n^2/D),
```

where $`J`$ is a fixed constant. This completes the upper bound. $`\square`$
