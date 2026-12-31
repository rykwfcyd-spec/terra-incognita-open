# Four binary readings with color symmetry always have a finite equilibrium explanation

[Overview](README.md) · [Binary question](BINARY.md) · [First extremum](EDGE.md)

## 1. Claim and reduction to an extremum

**Theorem.** Suppose a law of four consecutive binary readings comes from a stationary reversible Markov chain on a standard Borel space. If exchanging the two colors leaves that law invariant, it also comes from a finite stationary reversible Markov chain. We allow zero word probabilities.

Symmetry is imposed only on the given four positions. We can randomize the naming of the colors by one fair coin used throughout a trajectory. It therefore suffices to match the distribution of the three successive *changes*. This is a distribution on triples of edges, in contrast to [the earlier result for triples of vertex readings](TRIPLES.md).

Write $`x\in[0,1]`$ for the conditional chance of changing color from a vertex, and $`y`$ for the corresponding value one step later. Write $`S,C`$ for the two symmetric subprobability measures of $`(x,y)`$ on a stay and a change, with first marginals
```math
                S_1=(1-x)\mu,\qquad C_1=x\mu
```
for the stationary prediction law $`\mu`$. Conversely every such pair works. Use the edge flow to define transitions and carry an independent fair color that flips on $`C`$. Given the middle edge, the outer change indicators are independent with means $`x,y`$, by reversibility. Thus the four coordinates
```math
       \int x\,d\mu,\qquad \int x^2\,d\mu,\qquad
                       \int xy\,dS,\qquad\int xy\,dC              \qquad\text{(1)}
```
determine the desired law. Indeed they specify the mass, the two equal first moments and the product moment on each middle edge type.

The set of (1) is compact and convex by weak compactness on the square and the linear constraints. It is full dimensional. On a two-point interior support for $`\mu`$, the two couplings can be varied independently to vary their product moments. The first two coordinates have full two-dimensional affine span already on single points. Each boundary point therefore maximizes a nonconstant linear functional. Interior points are mixtures of two boundary points. It suffices to show that **every** maximizer of
```math
          \int q(x)\,d\mu-a\int xy\,dS-b\int xy\,dC               \qquad\text{(2)}
```
has the coordinates of a finite device, for any quadratic or lower degree $`q`$ and real $`a,b`$, excluding the constant functional. Subtract the maximum from $`q`$, making (2) at most zero.

We use the finite moment reduction in [Bayer and Teichmann, Corollary 2](https://arxiv.org/pdf/math/0502473#page=4). An average of vectors with finitely many integrable coordinates belongs to their ordinary convex hull up to deleting a null set, even when the range is not closed. One proof takes the closed convex hull of the essential range. At a relative boundary mean the supporting linear functional is equal to its mean almost surely, reducing the dimension. At a relative interior mean approximate the vertices of an enclosing simplex by finite convex combinations from the range. Thus a mixture over finite devices of unbounded sizes still needs only finitely many devices for (1).

## 2. Penalties that vanish or favor agreement

The exchange $`x\mapsto1-x`$, $`S\leftrightarrow C`$ preserves the form of (2), after changing $`q`$ by a polynomial of degree at most two. If $`a<0`$, the stay coupling must be diagonal since $`\int xy\,dS\le\int x^2\,dS_1`$ with equality only there. Replace $`C`$ by a finite symmetric measure preserving its mass, its product moment and the needed single-end moments. More explicitly preserve, in addition to $`xy`$, the symmetric averages of the functions $`x^j/x`$ on its endpoints for $`j=0,1,2,3`$. They are integrable because $`C_1=x\mu`$ and $`C`$ has no endpoint at zero. Keep $`\mu(\{0\})`$, recover the other masses by division by $`x`$, and place $`S`$ on the diagonal. This preserves (1). The same argument applies after exchange if $`b<0`$.

If $`a=b=0`$, $`\mu`$ is concentrated on the finite maximum set of the nonconstant polynomial $`q`$. Suppose then $`a=0<b`$. Necessarily $`q(0)\le0`$, and on $`0<x,y\le1`$
```math
             H(x,y)=\frac{q(x)}{2x}+\frac{q(y)}{2y}-bxy\le0.
```
Indeed any symmetric pair there may be used as $`C`$ after scaling its first marginal divided by $`x`$ to a probability and filling the remaining stays diagonally. At a maximum $`C`$ is carried by the zeros of $`H`$, since (2) is $`\int H\,dC+\mu(\{0\})q(0)`$.

For $`q(0)<0`$ there are only finitely many such zeros. With both coordinates interior the derivative equations say $`y=f(x)`$ and $`x=f(y)`$ where $`f(x)=(q_2-q(0)/x^2)/(2b)`$ and $`q_2`$ is the quadratic coefficient. The rational function $`f\circ f`$ has degree four and is not the identity. On either outer edge with one variable one, clearing the denominator gives a nonzero polynomial. Thus $`\mu`$ has finite support.

For $`q(0)=0`$, $`H`$ is bilinear and nonpositive on the closed square. Since it is nonconstant, an interior zero is impossible by bilinear interpolation from the corners. Every change thus touches $`1`$. Keep $`\mu(\{1\})`$ and reduce $`S`$ to a finite measure preserving its mass, product moment and symmetrized endpoint functions $`x^j/(1-x)`$ for $`j=0,1,2`$. Recover $`\mu`$ below one by division. The total change mass from below one is unchanged, so connect it all to one and fill the remaining change mass at $`(1,1)`$. This preserves the change product moment as well, since it is twice $`\int_{x<1}x^2\,d\mu`$ plus the unchanged loop mass. This settles all degenerate normals.

## 3. The two decreasing maps and their supporting inequalities

Now $`a,b>0`$. The exchange argument for oppositely ordered endpoints in [the first extremum](EDGE.md#3-edge-derivatives-and-the-absence-of-splitting) makes each edge support nonincreasing. At almost every interior $`x`$ each kind of edge has a unique destination. We give the variation argument including the inequalities we will need.

Allow marked vertices and let $`f(x),g(x)`$ initially denote the conditional mean neighboring prediction by a stay or change at that vertex, respectively. Define
```math
 \begin{split}
   m_x&=a(1-x)f(x)+bxg(x),
   \\ F(x)&=q(x)-x(q'(x)-2m_x),
   \\ G(x)&=q(x)+(1-x)(q'(x)-2m_x).
 \end{split}
```
For marked vertices these quantities may depend on the mark. As in the derivative of [the sign objective](EDGE.md#3-edge-derivatives-and-the-absence-of-splitting), varying a symmetric flow and recomputing the conditional change probability gives
```math
  F(x)+F(y)=2axy\quad (S\text{-a.e.}),\qquad
  G(x)+G(y)=2bxy\quad (C\text{-a.e.}).                            \qquad\text{(3)}
```
Indeed an extra edge of type $`e=0,1`$ changes the endpoint prediction with factor $`e-x`$ per unit of added mass relative to the vertex mass. The endpoint contribution besides the edge product is $`q(x)+(e-x)(q'(x)-2m_x)`$. The maximum is normalized to zero. Both positive and negative variations by a bounded multiple of the current flow are allowed. Splitting vertices by independently marked neighbors as in that proof, (3) on a stay edge forces the conditional change destination to be unique, since its unused mark has nonzero coefficient $`2b x^2`$ for interior $`x`$. A change edge forces the stay destination to be unique in the same way.

Use $`f,g`$ for the resulting actual destinations on the interior. Adding any small positive symmetric flow whose endpoint measures have bounded densities against the stationary law gives the corresponding inequalities
```math
     F(x)+F(y)\le 2axy,\qquad G(x)+G(y)\le 2bxy.                 \qquad\text{(4)}
```
They hold for every pair in the closed support of the vertex data $`(x,F,G)`$ by taking products of normalized restrictions to neighborhoods and symmetrizing. The derivative is valid for this addition too, since the ratio of new to old vertex mass is bounded. Equations (3) hold on the closed support of the edge data. We use a full-measure set from which all finite continuations respect these facts and the support order.

For $`x<x'`$ with interior predictions and their specified neighbors, (3) and (4) imply
```math
  2a f(x')\le\frac{F(x')-F(x)}{x'-x}\le2a f(x),\qquad
  2b g(x')\le\frac{G(x')-G(x)}{x'-x}\le2b g(x).                 \qquad\text{(5)}
```
Two exact identities will be useful,
```math
       q(x)=(1-x)F(x)+xG(x),\qquad q'(x)=G(x)-F(x)+2m_x.         \qquad\text{(6)}
```

## 4. Where could an infinite path go?

We may suppose there is positive probability of both signs. Then $`g(x)\ge f(x)`$ at the selected interior vertices. In fact the normalized $`C`$ endpoint law strictly stochastically dominates the normalized $`S`$ law at any threshold with positive $`\mu`$ mass on both sides, since their densities are proportional to $`x`$ and $`1-x`$. If $`g(x)<t<f(x)`$, the ordering of edge supports implies, writing $`P_C,P_S`$ for the normalized edge laws,
```math
 P_C(y>t)\le P_C(x_{\rm start}\lt x)
             \le P_S(x_{\rm start}\lt x)\le P_S(y>t).
```
This contradicts strict dominance at $`t`$, since both specified destinations are in the support of $`\mu`$.

Follow a ray of interior predictions by alternating signs, starting with a change,
```math
       x_j \ \xrightarrow{C}\ y_j \ \xrightarrow{S}\ x_{j+1}.
```
By reversibility and uniqueness, $`g(y_j)=x_j`$ and $`f(x_{j+1})=y_j`$. Thus $`x_j`$ is nonincreasing and $`y_j`$ nondecreasing. If either repeats a value the ray repeats a pair. Suppose there is an infinite nonrepeating ray. Write $`l,h`$ for the respective limits. Both edge supports contain $`(l,h),(h,l)`$.

In fact **all mass lies between the limits**, and $`l<h`$. To see this, let $`l_0=\min(l,h)`$ and $`h_0=\max(l,h)`$. From below $`l_0`$ the only possible neighbors are at or above $`h_0`$, and conversely from above $`h_0`$. An interior atom at a limit must have both maps taking it to the opposite limit. Indeed (5) makes $`F,G`$ continuous along the ray approaching this atom. By (6) the same is true of $`m_x`$. Both maps are monotone and are approached from the same side, so equality of the positive weighted mean forces equality of both destinations.

If both limits are interior, the strict exterior sets therefore connect only with each other up to null sets. Their masses under $`C_1`$ must be equal, and the same holds under $`S_1`$. This would give equal $`\mu`$ masses and equal first moments on disjoint strictly ordered sets, impossible for positive masses. If $`l_0=0`$, points above $`h_0`$ could change only to zero, impossible since $`C_1`$ has no mass there. If $`h_0=1`$, use stays from below $`l_0`$ instead. Thus the asserted support bound holds in every case. Since the ray is strictly monotone on each parity and lies in the support, its descending part must approach the smaller limit, and its ascending part the larger.

## 5. How fast could a ray approach its two limits?

Set
```math
 m=(l+h)/2,\quad d=(h-l)/2>0,\quad
 A=a(1-m)+bm,\quad D=a-b,\quad \rho=Dd/A.
```
In particular $`|\rho|<1`$ since both endpoint weights $`A\pm Dd`$ are positive. Use limiting values $`F(l),F(h),G(l),G(h)`$ along this ray. Write their secant slopes as $`s_F,s_G`$ and put
```math
        H=\tfrac12\big(s_F-2am-s_G+2bm\big).
```
Here $`H`$ is a scalar, unrelated to the function of Section 2. Equations (3) and (6) determine $`q`$. In centered coordinates $`t=x-m`$ the exact identity is
```math
 q(x)=(A-Dt)(m^2+2mt-t^2)
                   -H(t^2+d^2)+D(3d^2t-t^3).                   \qquad\text{(7)}
```
For verification the two means of the endpoint values of $`F,G`$ are $`alh,blh`$. By (6) the quadratic coefficient $`q_2`$ is $`(s_G-s_F)/2+(b-a)m-A=2(b-a)m-A-H`$. The average of the two endpoint derivatives is $`(b-a)(m^2-3d^2)+2Am`$. The average of the endpoint values of $`q`$ is $`Alh+(s_G-s_F)d^2`$. These give (7).

Let $`u_j=x_j-x_{j+1}>0`$ and $`v_j=y_{j+1}-y_j>0`$. Subtract the derivative identity in (6) at consecutive $`x_j`$, and likewise at consecutive $`y_j`$. Using (5) for the slopes gives
```math
 \begin{split}
 (L_l+o(1))u_j &= a(1-x_{j+1}) v_{j-1}+b x_{j+1} v_j,
 \\ (L_h+o(1))v_j &= a(1-y_{j+1}) u_{j+1}+b y_{j+1} u_j,
 \\ L_l &= 2(b-a)h-q_2=A+H-2Dd,
 \\ L_h &= 2(b-a)l-q_2=A+H+2Dd .
 \end{split}                                                      \qquad\text{(8)}
```
For example, the change in $`m_x`$ coming from its weights alone has slope $`b g(x_j)-a f(x_j)`$, while the changes of the two neighbors have the weights at $`x_{j+1}`$. These are the two terms on the first right-hand side. No regularity of the maps between the points of the ray is used.

Both limiting coefficients are nonnegative. Eliminating the $`v`$'s gives an inequality
```math
               d_j u_j\ge p_j u_{j-1}+r_j u_{j+1}
```
with nonnegative $`p_j,r_j`$ and limits
```math
 \begin{split}
 d_* &= L_l L_h-a^2(1-l)(1-h)-b^2lh,
 \\ p_* &= ab(1-l)h,\qquad r_*=ab\,l(1-h),\qquad p_*>r_* .
 \end{split}
```
Indeed multiply the first equation by the larger of the two actual coefficients in the second equation for $`j-1,j`$. Substituting both right-hand sides gives the inequality with exactly the stated limits, even if a limiting coefficient vanishes.

Necessarily $`d_*\ge p_*+r_*`$. Otherwise for all large $`j`$ we have $`p_j>r_j`$ and $`p_j+r_j-d_j`$ bounded below by a positive constant. Since $`u_j\to0`$, take a large $`j`$ with $`z_j=u_j/u_{j-1}\le1`$. Then
```math
 r_j(z_{j+1}-z_j)\le d_j-p_j/z_j-r_j z_j
                               \le d_j-p_j-r_j<0.
```
A zero $`r_j`$ is impossible, and the ratios would decrease by at least a fixed amount until nonpositive. This proves the necessity. Adding the two subtracted diagonal terms gives
```math
             (A+H)^2-4D^2d^2 \ \ge\ A^2-D^2d^2,
 \qquad       H/A\ge \sqrt{1+3\rho^2}-1 .                        \qquad\text{(9)}
```

## 6. The same coefficients preclude a maximizing law

We prove that (7) and (9) are incompatible with a nonrepeating optimizing ray. Let $`\nu=a S+b C`$. Its first marginal is $`(A-Dt)\mu`$. With $`u=(x-m)/d,\ v=(y-m)/d`$ we have $`|u|,|v|\le1`$ by Section 4. Define
```math
  \alpha=\sqrt{1+3\rho^2},\qquad
  \phi(u)=\frac{-(\alpha-1)(1+u^2)+\rho u(3-u^2)}{1-\rho u}.
```
Using (7) in (2) and symmetrizing gives
```math
 0\le\frac{d^2}{2}\int
         \left[\phi(u)+\phi(v)-(u+v)^2\right]\,d\nu.              \qquad\text{(10)}
```
In fact the first term of (7) after subtracting $`xy`$ in the $`\nu`$ integral gives exactly $`-d^2(u+v)^2/2`$ after averaging the two orientations. The remaining terms divided by $`A-Dt`$ are at most $`d^2\phi(u)`$ by (9). If $`\rho=0`$, (10) forces $`x+y=2m`$ on both signs, so the ray cannot be nonrepeating.

For $`0<|\rho|<1`$ we prove the strict pointwise reverse of (10). Put
```math
 s=1-\rho u,\quad t'=1-\rho v,\quad p=st',\quad
 c=\alpha-1,\quad k=1-c,\quad p_0=1-c^2/3.
```
Here $`0<c<1`$, and $`s,t',p>0`$. Clearing the two denominators, or dividing each quadratic in
```math
                 u^2-\phi(u)
                     =\frac{\alpha u^2-3\rho u+\alpha-1}{1-\rho u},
```
gives
```math
 \rho^2[(u+v)^2-\phi(u)-\phi(v)]
            =2(p-1+c^2)+k(s+t')(p_0/p-1).                      \qquad\text{(11)}
```
If $`p\le p_0`$, use $`s+t'\ge2\sqrt p`$. With $`z=\sqrt p`$ the right side of (11) is at least $`2/z`$ times
```math
               z^3-(1-c)z^2-(1-c^2)z+(1-c)(1-c^2/3).
```
This cubic has discriminant $`-4c^2(1-c)^2(c+2)^2/3<0`$. It has only one real root, which is negative since its constant is positive. Thus the expression is strictly positive.

If $`p>p_0`$, use $`s+t'\le p+1+\rho^2`$, since $`(1-s)(1-t')=\rho^2uv\ge-\rho^2`$. We have $`k(p+1+\rho^2)\le2p`$ at $`p=p_0`$, with slack $`4c/3`$, and hence for all larger $`p`$. The right side of (11) is at least $`2(p_0-1+c^2)=4c^2/3>0`$. This contradiction to (10) rules out every infinite nonrepeating ray on the selected set.

## 7. Returning to finite devices

At boundary vertices of prediction zero or one, split by the adjacent prediction as in [the first extremum](EDGE.md#5-boundary-branching-and-the-original-colors). Each sign now leads to at most one neighbor. A connected component with infinitely many distinct vertices and degree at most two would contain a nonrepeating ray, with all vertices interior after the first and alternating signs. Thus almost all components are finite. This argument allows the size to depend on the component.

A measurable component label is obtained by taking the lexicographically least reachable marked state. Reachability here uses the countable collection of finite compositions of the two partial neighbor maps, and the minimum is attained on each finite component. Disintegrate the symmetric flow by this label. Its conditional law still uses the same neighbor probabilities since the label is a function of the starting vertex. The moment reduction of Section 1 gives a finite mixture of finite chains with the same four coordinates. Carrying the fair color as at the start proves the theorem. $`\square`$

### Reproduction and scope

The only symbolic factorization in the last inequality can for instance be checked by applying $`B^2C^2-4C^3-4B^3D-27D^2+18BCD`$ to the coefficients of the monic cubic $`z^3+Bz^2+Cz+D`$. The ordering argument is the usual one-dimensional rearrangement inequality, applied separately to each edge type. Neither rearrangement nor moment reduction alone gives the finite explanation, since the two couplings must realize the *same* vertex law with different weights. The key extra constraint in this proof is the inequality (9) from a hypothetical limiting ray.

Color symmetry is a substantive restriction here. In [the binary family](BINARY.md) the two reflection constants differ, so the two stay couplings cannot be combined this way.
