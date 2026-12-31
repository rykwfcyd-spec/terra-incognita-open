# Checking the four value functions with integer arithmetic

[The theorem using these functions](FOLD.md) · [Check](check.py) · [Candidate polynomials](fold.json) · [Optional search](fold_search.py)

This note supplies the numerical part of [the path proof](FOLD.md#3-choosing-an-outward-role-at-each-vertex). It uses a posteriori bounds. A failure of the search to find the best path would be immaterial if these inequalities still held. All maxima over a continuous interval below use explicit error bounds between evaluated points.

## 1. Inputs and arithmetic

Use the roles, $`a,b,g,p,q`$ and $`I_j`$ of the path proof. Indices are cyclic, $`k=j+1`$. Write $`S=2^{208}`$. Divide the integers in the certificate by $`S`$ to give the trial score $`m`$, central coordinate $`t_0`$, and coefficients of Chebyshev polynomials $`P_j`$ (phi) and $`Y_j`$ (next), with the constant coefficient taken at full weight. The argument on $`I_j`$ is $`(2z-a_j-b_j)/(b_j-a_j)`$. These are degree at most 64.

The Python checker uses only scaled integers for all comparisons. The recurrence $`T_0=1,T_1=X,T_{n+1}=2XT_n-T_{n-1}`$ converts the Chebyshev polynomials exactly to ordinary powers of $`X`$. The code checks the following absolute coefficient sums in that basis, with differentiation **in the physical argument** $`z`$:
```math
  \|P_j^{(k)}\|_{\text{coeff},1}< (2,3,4,8,85)_k
      \quad(0\le k\le4),\qquad
  \|Y_j^{(k)}\|_{\text{coeff},1}<2\quad(0\le k\le1).
```
The derivative coefficients are rounded down by less than $`1/S`$ after the check. The bounds control values on the unit interval in absolute argument, and extending the physical interval by $`0.00002`$ at either end costs a factor less than $`1.01`$ by $`(1+0.00004/0.69)^{64}`$. In particular the extended third and fourth derivative bounds may be taken as 9 and 86.

Here are rounding details for reproducing the comparisons. A scaled product or division followed by rounding down has error less than $`1/S`$ in its final units. At an exact stored input, Horner evaluation with coefficient errors and all 65 product roundings costs at most $`132/S`$ also on the short extension above. The rounded affine normalization of an input changes this by less than $`10^4/S`$ by the same coefficient bounds. Thus even allowing ten units of input rounding in physical variables, $`10^{-50}`$ suffices for any individual polynomial or derivative evaluation. In the elementary expressions of the checker with inputs of magnitude at most 100 and inverse denominators below 10 in real units, the unused $`10^{-40}`$ margin suffices. For example in the residuals there are at most two composed evaluations with intermediate error multipliers bounded by 86, then sums and products with factors of magnitude below 100. The inverse routine uses its proposed point only after checking the derivative residual there. Separate endpoint and Taylor bounds below use much larger slack. No floating-point comparisons are needed. All displayed decimal thresholds denote rational numbers.

## 2. Domains, weights and residuals

The domain check divides each $`I_j`$ into 10,000 equal intervals. At their midpoints use physical radius $`1/20000`$, with added slack $`10^{-40}`$. The bounds on $`Y'_j`$ and $`P_j'''`$ above certify
```math
  a_k+10^{-4}\lt Y_j(z)\lt b_k-10^{-4},\qquad P_j''(z)>1.4 .
```
The weights used for orders $`i=0,1,2`$ are
```math
      \omega_{ij}(z)= w_{ij}(1-3z/4)/1000 ,
```
where the three successive vectors $`w_i`$ are $`(1000,707,728,889)`$, $`(1000,958,997,901)`$ and $`(1000,1299,1364,913)`$. All weights are between $`0.17`$ and $`1.6`$. The same intervals certify
```math
      r_j(z)\left(\frac{2}{P_k''(v)}\right)^i
                  \frac{\omega_{ik}(v)}{\omega_{ij}(z)}\le0.99     \qquad\text{(1)}
```
for $`|v-Y_j(z)|\le10^{-16}`$. Indeed the checker uses the lowest possible input for $`r_j`$, the highest for the weight in the denominator, and a lower bound on $`v`$ and on the curvature at $`v`$. The two latter bounds are both reduced by a further $`10^{-12}`$, more than enough for this perturbation. We use $`\omega_{0j}`$ in the path proof.

For the residual test put $`Y=Y_j(z)`$, $`H=m+P_k(Y)-2zY`$, $`D=2+2g_jz`$ and $`E=2-2g_jz`$. The four polynomials tested are
```math
\begin{split}
 I &= P_k'(Y)-2z,
 \\ R_0&=DP_j-EH-2(p_jz^2+q_jz),
 \\ R_1&=DP_j'+2EY+2g_j(P_j+H)-2(2p_jz+q_j),
 \\ R_2&=(DP_j''+4g_jP_j'-8g_jY-4p_j)P_k''(Y)+4E .
\end{split}                                                       \qquad\text{(2)}
```
These have degree at most 4097. The primed polynomials in (2) are individual derivatives, without differentiating the trial map $`Y`$. At an exact minimizer the derivative of the minimized expression in (3) of the path proof is $`-2T_j`$, and its second derivative is $`-4/\Phi_k''(T_j)`$, which explains the last two residuals.

The code samples at the 8193 normalized points $`\cos(i\pi/8192)`$ including the ends. The half-angle rule uses integer square roots. To bound node error, in going from denominator $`n`$ to $`2n`$ the value at $`-1`$ stays exact. At all other inputs $`1+x\ge 2/n^2`$ by $`\sin(\pi/(2n))\ge1/n`$. Including previous errors, the derivative of $`\sqrt{(1+x)/2}`$ stays below $`n`$. The half-angle error is therefore bounded recursively by $`e_{2n}\le n e_n+1/S`$ starting with $`e_2=0`$, hence by $`2^{80}/S`$. From (2) and the derivative bounds the residual slopes in normalized coordinates are below $`10^5`$. Node errors plus roundings cost less than $`10^{-33}`$ on each sample.

The sampled absolute bounds in order are $`10^{-29},10^{-31},10^{-28},10^{-24}`$. For a polynomial of degree $`d<8192`$ the supremum is at most $`\sqrt{1+2d}`$ times its largest absolute value at these exact nodes. Indeed the functions $`1,\sqrt2\cos(k\theta)`$ for $`1\le k\le d`$ are orthonormal on the nodes with weights $`1/8192`$ and half weight at the ends, by the finite geometric sum. Apply Cauchy–Schwarz to the cosine expansion. This yields uniform bounds
```math
             |I|\le 2\cdot10^{-27},\quad
             |R_0|\le2\cdot10^{-29},\quad
             |R_1|\le2\cdot10^{-26},\quad
             |R_2|\le2\cdot10^{-22}.                             \qquad\text{(3)}
```

## 3. From the polynomials to actual functions

For any fixed $`M`$ with $`|M-m|\le10^{-25}`$ let $`\mathcal B_M`$ take a tuple $`Q`$ to the right hand side of [equation (3)](FOLD.md#3-choosing-an-outward-role-at-each-vertex) divided by $`1+g_j z`$, using the core intervals. Begin the iteration at $`P`$. The following bounds are invariant for twice continuously differentiable iterates,
```math
 |Q_j^{(i)}(z)-P_j^{(i)}(z)|\le \omega_{ij}(z)e_i,\qquad
                 (e_0,e_1,e_2)=(10^{-21},10^{-17},10^{-11}).     \qquad\text{(4)}
```
To check this first use $`Q=P`$ and $`M=m`$. The minimizer differs from $`Y`$ by at most $`2\cdot10^{-27}/1.4`$ by (3), strict curvature and the domain margins. For the minimized value the error in using $`Y`$ is at most $`|I|^2/(2\cdot1.4)`$ by strong convexity. Using $`D\ge1.56`$ and the derivative bounds in (2)–(3) gives
```math
           |(\mathcal B_m P-P)^{(i)}|
                 \le (2\cdot10^{-29},10^{-24},10^{-20})_i .
```
For instance divide the first value residual by $`D`$, then the slope residual by $`D`$ with the already bounded value error, and the curvature residual by $`D P_k''(Y)`$ with the slope error. Replacing $`Y`$ there by the true minimizer changes $`P_k''`$ by at most $`8\cdot 2\cdot10^{-27}/1.4`$.

For a general $`Q`$ in (4) the minimizing point $`v`$ is interior and $`|v-Y|<2\cdot10^{-17}`$, since $`Q_k''>1.39`$. In comparing $`Q`$ with $`P`$, let $`v_0`$ minimize for $`P`$. The minimized expressions including $`M`$ differ by at most
```math
 B_0=10^{-25}+\max(\omega_{0k}(v),\omega_{0k}(v_0))e_0 .
```
Also $`|v-v_0|\le \omega_{1k}(v)e_1/P_k''(\xi)`$ for an intermediate $`\xi`$. In (1) the bounds apply equally when curvature and weight use different points in the stated neighborhood, by the independent margins. Write $`r=r_j(z)`$, so $`r<1.57`$, $`|r'|<3.3`$ and $`|r''|<8.5`$. The respective differences in the updated functions are bounded by
```math
 \begin{split}
    &r B_0,
    \\ &|r'|B_0+2r|v-v_0|,
    \\ &|r''|B_0+4|r'||v-v_0|
        +4r\,\frac{\omega_{2k}(v)e_2+8|v-v_0|}
                       {Q_k''(v)P_k''(v_0)} .
 \end{split}
```
In the last denominator replacing the curvature of $`Q`$ by that of $`P`$ costs a relative factor less than $`1+2\cdot10^{-11}`$. By (1), the terms of order $`e_i`$ in each line are at most $`0.991\omega_{ij}(z)e_i`$. The remaining terms including the starting residuals are respectively below $`2\cdot10^{-25},7\cdot10^{-21},10^{-15}`$. Each is less than the available $`0.009\omega_{ij}(z)e_i`$. This proves (4).

In the weighted supremum norm with weights $`\omega_0`$ the update contracts distances between any two iterates by a factor at most $`0.99`$, by evaluating their minima at the two minimizing points and applying (1). The iterates converge uniformly to $`\Phi`$. The uniform derivative and curvature bounds give convergence in $`C^1`$ by compactness, and the second derivative bounds in (4) hold almost everywhere for the limit by integration. This is enough for every use of differentiation below. The core maps $`T_j`$ satisfy $`|T_j-Y_j|<2\cdot10^{-17}`$. At $`M=m`$ the actual value error is smaller,
```math
                  \|\Phi-P\|_\infty\le2\cdot10^{-26},             \qquad\text{(5)}
```
by summing the value residual with ratio $`0.99`$ in the weighted norm. The limit depends continuously and nondecreasingly on $`M`$ since each update is order preserving and the convergence is uniform over the score interval.

## 4. Fixing the score

For each trial $`M`$ let $`t(M)`$ minimize $`\Phi_2(t)+t^2`$ on $`I_2`$. The conditions on $`t_0`$ in the endpoint check are
```math
 0.0747\lt t_0<0.0748,\quad
 |P_2'(t_0)+2t_0|<2\cdot10^{-40},\quad
 |m+2P_2(t_0)+2t_0^2|<2\cdot10^{-40}.
```
By (4) and curvature, $`|t(M)-t_0|<10^{-17}`$. The function
```math
                    M+2\min_{t\in I_2}(\Phi_2(t)+t^2)
```
is continuous and increases by at least the increase in $`M`$. At $`M=m`$ its absolute value is at most $`5\cdot10^{-26}`$ by (5), using strong convexity to bound the loss at $`t_0`$ for $`P_2`$. Hence there is a unique root in the asserted interval. Use this $`M`$ and $`u_*=t(M)`$. The minimizer is interior, so $`\Phi_2'(u_*)+2u_*=0`$.

## 5. Extension outside the four core intervals

Use constant extension curvatures $`K=(1.4,1.6,1.8,2)`$, the last number serving only as a lower bound near the last right endpoint. For $`j<3`$ let $`x=b_j`$, $`t=T_j(x)`$. The endpoint checks using $`P`$ give $`0<b_k-t<1/700`$ up to $`10^{-15}`$ and $`P_k''(b_k)>K_k+0.1`$. Consequently $`\Phi_k''\ge K_k`$ from $`t`$ to the right end, by (4), the bound on $`P_k'''`$ and the extension. For $`z=x+h`$ with $`h\ge0`$ the minimum of $`\Phi_k(y)-2zy`$ can be taken at $`y\ge t`$. It is at least its value for $`z=x`$ minus $`2th+2h^2/K_k`$ by completing the square.

In the extended equation take right side minus left side. The constant and linear terms of this bound cancel at $`x`$ by (3) of the path proof and its derivative. The two remaining coefficients at degrees two and three are
```math
    p_j-g_j\Phi_j'(x)-K_j(1+g_jx)/2+2g_jt-2(1-g_jx)/K_k,
    \qquad g_j(2/K_k-K_j/2).
```
The first is above $`0.09`$ by the check with $`P`$ at threshold $`0.1`$ and (4), the second is positive by the curvature choices. This proves the strict extension inequality, with a quadratic lower bound on the slack. On the cores extending the next interval leaves the minimizer unchanged by convexity.

## 6. The two outward ends and the two inward ends

For the two outward ends in [Section 4 of the path proof](FOLD.md#4-joining-the-two-sides) it suffices to evaluate the two suprema in (5) there at any test points at the lower thresholds. The endpoint routine uses the near solutions of $`P_k'(t)=2a_j`$ inside $`I_k`$. The resulting lower bounds exceed $`1/4000`$ before the errors in (4) and in the score are included. In particular each actual slack exceeds $`1/5000`$. The same routine bounds the minimizing point $`T_1(a_1)`$ below by $`0.08`$.

Now minimize
```math
                 M+\Phi_l(x)+\Phi_k(y)+2xy,\qquad
                l=3-j,\quad k=j+1\bmod4,
```
over their full extended intervals. Case $`j=2`$ is the transpose of $`j=0`$. For $`j=0,1,3`$ respectively use
```math
                  U_j=0.243490,\quad 0.084394,\quad -0.187833.
```
The check gives $`P_l'(U_j)+2a_k>10^{-7}`$, hence $`x\le U_j`$ suffices by convexity in $`x`$. For $`x\in[a_l,U_j]`$ minimize in $`y`$ first. The comparison polynomial expression is
```math
  B(x)=m+P_l(x)+P_k(y(x))+2xy(x),\qquad P_k'(y(x))=-2x .         \qquad\text{(6)}
```
Allow the polynomial root to go just below $`a_k`$. By the derivative bounds above, the root used here minimizes the polynomial on this extended neighborhood. If the constrained minimum is at $`a_k`$, relaxing that constraint only lowers the minimum. For every $`x`$ in these short intervals the unconstrained root is within the core or its extension by $`0.00002`$. Indeed at every cell midpoint the inverse routine checks $`y>a_k-10^{-5}`$ with residual below $`2\cdot10^{-37}`$. For the cells of radius at most $`0.00002`$ this alone would allow a larger margin. To check the interval ends directly, evaluate the inverse at $`U_j`$ as well. Monotonicity then bounds the root throughout. The derivative lower bound on this neighborhood is $`1.39`$. A successful inverse call therefore locates the root to error below $`10^{-35}`$ by the mean value theorem. At the upper end in $`y`$ the maximum root is at $`x=a_l`$ and is also interior by the endpoint calculation.

Differentiation gives
```math
 \begin{split}
 B' &=P_l'(x)+2y,
 \\ B''&=P_l''(x)-4/P_k''(y),
 \\ B'''&=P_l'''(x)-8P_k'''(y)/P_k''(y)^3 .
 \end{split}
```
The fourth derivative has absolute value at most $`86+16\cdot86/1.39^4+48\cdot9^2/1.39^5<10^4`$. For $`j=0,3`$ the checker bounds $`B`$ below by $`10^{-12}`$ using the cubic Taylor polynomial on each cell of radius at most $`1/50000`$, subtracting absolute contributions and $`500`$ times the fourth power of the radius. The $`10^{-25}`$ slack in the arithmetic tests easily covers errors in roots, midpoints and scaled divisions. For instance each midpoint is within $`2/S`$ and all three displayed derivative formulas at an inverse root change by less than $`10^{-30}`$ for a root perturbation of $`10^{-35}`$. Equation (4) and the score interval leave strict positivity for the true minimized value.

For $`j=1`$ the same check bounds $`B''`$ below by $`2\cdot10^{-8}`$ using cells of radius at most $`10^{-6}`$, first-order Taylor for $`B''`$ and the fourth derivative bound. Whenever the minimizing $`y`$ for the true functions is interior, it is within $`2\cdot10^{-17}`$ of the comparison root. By (4) the second derivative of the true reduced objective is at least $`10^{-8}`$ almost everywhere there. Indeed replacing the two curvatures and the root in $`B''`$ costs less than $`10^{-9}`$. On a portion where the minimizer is the boundary, the second derivative is simply $`\Phi_l''(x)\ge1.39`$. The reduced derivative is continuous and Lipschitz since the minimizer is the clipped inverse of a strongly increasing function. The almost-everywhere bounds are valid under the change of variable in the interior because the inverse is bi-Lipschitz. Thus the reduced objective is strongly convex throughout this interval. At $`x=y=u_*`$ the value and both derivatives vanish by Section 4. This proves unique equality, and strong convexity first in $`y`$ and then in $`x`$ gives a quadratic lower bound on the slack near that point. Compactness supplies a positive bound away from it.

## 7. Actual probabilities

Start at the folded endpoint in [equation (7)](FOLD.md#5-attainment-and-rigidity). Starting coordinate error $`10^{-16}`$ suffices by Section 4. Each forward step can use the integer polynomial $`Y_j`$ and propagate the absolute radius by $`e\mapsto1.44 e+10^{-16}`$, by the bounds above. The routine checks that the whole coordinate interval lies inside its core before every use. It multiplies intervals of nonnegative weights with outward rounding and sums the masses of the eight possible routes of three steps from each starting position below 60. The three extra vertices cover every forward route needed. The unnormalized vertex mass from position 60 onwards is at most $`2500 w_{59}`$ by (4) of the path proof and summation of a geometric series. Adding this error to either numerator or denominator in the appropriate direction gives the reported intervals.

The exact value functions can also be approximated to any desired precision. The update on the cores contracts within the certified iteration by (1). At fixed trial $`M`$ start with $`P`$, and bound the iteration tail by the first increment times the geometric tail in the weighted norm. Each finite iterate can be evaluated to arbitrary precision by bounded one-dimensional minimization, for example by a rational grid using the derivative bounds. Bisection for the central score can use Section 4's slope lower bound, so a small residual also supplies a stopping criterion when the sign is undecided. The orbit and any fixed word probability then follow by truncation with the geometric tail bound. The included checker implements the shorter fixed-accuracy certificate.

The discrete cosine identity, envelope differentiation and contraction principle here are elementary tools. The numerical issue particular to this example is the small difference between distinct joins. All joins, not just a sampled list of paths, enter the proof.

## 8. Rounding the exponent

For the [horizon exponent](HORIZON.md) the checker bounds both negative logarithms at the rational endpoints of the certified intervals. Double each input until it reaches the interval from one half to one. Add one log of two for each doubling. On this interval put $`z=(1-x)/(1+x)`$, so $`0\le z\le1/3`$. The odd series for $`-\log x`$ through degree 31 has a nonnegative remainder at most $`2(1/3)^{33}(9/8)/33`$ by geometric summation. The same estimate applies to the log of two. The exponent increases in the first negative logarithm and decreases in the second, so the two opposite corners suffice for rounding.
