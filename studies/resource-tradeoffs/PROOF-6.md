# Appendix I

[Sections 1–8](PROOF.md) · [Sections 9–13](PROOF-2.md) · [Appendices A–D](PROOF-3.md) · [Appendices E–G](PROOF-4.md) · [Appendix H](PROOF-5.md) · **Appendix I** · [Appendices J–K](PROOF-7.md) · [Appendices L–O](PROOF-8.md)

## Appendix I. Keeping a separate waiting site for every position

**Theorem M.** In the range of Appendix F, for the 104 names and for the 72 names with no fixed centre, the least stationary entropy over finite or countable candidates is

$$
 \frac{B_c}{12}\log N_1+O(1),\qquad
 N_1=\mathcal A_\alpha(h^2+\sqrt{ht\eta}+\eta),\qquad \eta=\sqrt s .
 \qquad\text{(I1)}
$$

The coefficient in the tail estimate (F2) can be attained up to $o(1)$ outside a bounded set. For each fixed $0<\beta<1$ the finite minimum is between $cN_1$ and $C_\beta(N_1+h^{-\beta})$. Under the power condition of Theorem K its order is $N_1$. In particular the two state-count exponents in (G2) and the following paragraph apply to both readings. The corresponding coefficients of $\log(1/h)$ are $B_c/24$ and $B_c/18$.

The lower bounds are Proposition J. It suffices to construct the 104 names since their exact law gives the desired 72 names on coarsening. We use (H1) and the notation $\tau,u,r,h,a,v,z$ there, with $\epsilon$ small. Outside (H1) use the bounds in Appendix F. Write $\gamma=hr$ in this appendix, using $\gamma_{\rm pol}=(2-\sqrt h)^{-2}$ for the weight of the polygon in type one. We need $\gamma$ small but impose no comparison between $\gamma^2$ and $h$.

The extra difficulty is the direct edge from a centre to its waiting copy. On that edge the target transports the entire internal position. A coordinate measuring the difference between the polygon and the zero point already uses the full leading transition probability. Even a small additional term of either sign requires a source of positive probability. Also a leaf now has its own waiting copy. To reach this copy a term arising from a one-step change at a centre must have the size of a **two-step** probability. We first derive the cancellations, then assign masses and check individual entries.

### I.1. Ordinary sites

Write $C_i,W_i$ for centre $i$ and its wait, and $L_i,D_i$ for the lists of its twelve leaves and their respective waits. The lists are block indices only. Every entry in either list has its own letter. Use the stationary orthonormal coordinates of Section 10.2. Denote the letter masses by $\pi_x$, and put $\kappa_i=\sqrt{d_i/2}$ at a centre, so $\pi_{W_i}=\kappa_i^2\pi_{C_i}$. The same rule holds at leaves. Use the unmodified target coordinates $V$ and transition $B=e^{hQ}$ in these coordinates. At $C,W$ use G.3's choice of polygon, zero point and types. The four nonconstant target coordinates in conditional normalization are

$$
 x=d,\ e',\ \sqrt6\mathrm{Re}z_{\rm ph},\ \sqrt6\mathrm{Im}z_{\rm ph},
$$

where $z_{\rm ph}$ is the phase coordinate of radius $2-\sqrt h$ on the polygon and zero elsewhere. The additional contrast $w$ of G.3 and the higher harmonics complete the space before splitting types two and three. The polygons, including the waits, have the same size $n$.

Split each of types two and three at $C_i$ into the same power of two of equiprobable signs. Use orthogonal nonconstant Walsh functions, that is the nontrivial products of independent fair signs on this set. Make the normalized functions on the two types agree, multiplying by $\sqrt{3/2}$, and provide a second copy changing sign on type three. They are mutually orthonormal. Assign a separate list of $`n_*`$ such functions from the first copy to each $`x`$. The number $`n_*`$ is fixed in I.3. Use the smallest power of two allowing these lists. Rotate $x_C$ through $a$ towards $p\cdot u$, where $u$ denotes the list of signs here and $p$ is a real unit column in that list. Denote the orthogonally rotated signs by $U$. Use distinct lists for the four rotations. Do not rotate the second copies.

Only the lists for $x=d$ at $i=0,3$ couple to other complement coordinates. At each corresponding $W_i$ use two signs in each of types two and three, obtaining one normalized sign and its reversed copy. Rotate $d_W$ towards the first sign through $a_0=a e_0$, $e_0=b^*p>0$ for a small column $b$ with positive entries. Write $U_0$ for the rotated sign there. For uncoupled lists put $b=0$ and $a_0=0$ and omit this added coordinate. In particular $W_1,W_2$ need no signs. As in H.5 each nonconstant ordinary function is extended by zero and divided by the square root of the ordinary fraction and of its letter mass for global normalization. Letter constants use the entire letter.

Use the block $T$ for the eight $w$ coordinates given by the exponential at time $h$ of the following symmetric matrix. Its diagonal at $C_i,W_i$ is $-d_i,-1$. Its edges are $\kappa_i$ on $C_i,W_i$ and $\sqrt{d_i d_j}/18$ on neighbouring centres. These are exactly the rates transporting the polygon versus zero-point distinction in (32). Preserve the higher harmonics by the corresponding interpolated block in (32). At each $W_i$ subtract from the same-letter block on $w$ and all higher harmonics

$$
 P_i I,\qquad P_i=\kappa_i^2 h r v^2/J , \qquad\text{(I2)}
$$

where $J$ is a large fixed positive integer. This small subtraction will agree to leading order with a change on all four nonconstant target coordinates there.

On a list of $U$ coordinates write $F=\mathrm{diag}(r_j)$ for positive rates close to $Jr$, and $G=(F-I)^{-1}$. On each list and its $U_0$ when present use the symmetric blocks

$$
 H_{UU}=I-hF,\qquad H_{U,U_0}=h\kappa_i b,\qquad
 H_{U_0,U_0}= B_{d_W,d_W}-h q_0,\qquad q_0=\kappa_i^2 b^*G b .
 \qquad\text{(I3)}
$$

Duplicate these blocks on the signs reversed on type three. Give unused signs and their reversed copies diagonal $1-hJr$. For each end $i$ of the edge $0,3$ connect its coupled $U$ list to $w$ at the other end, for both choices $C$ and $W$ there. Use column $-\chi h^j p'$ where $j$ is the distance between the letters in the square with the $C,W$ edges attached. Use $-\chi h^j/e_0$ for a link from $U_0$ to the corresponding $w$, again with the distance of its endpoints. Include the transposes. These links have no reversed-sign duplicates. Take $\chi$ sufficiently small after $e_0$ has a positive lower bound. The column $p'$ will obey $(p')^*p=1$.

Write $H_0$ for the block on $U,U_0,w$, including (I2) on $w$. The reversed signs, unused signs and higher harmonics do not enter this block. As in (H6) its fast eigenvalues are tuned to $z^j$ with different indices $j=J+1,\ldots,J+16 n_*$. The $r_j$ use the same indexing. On an uncoupled list set $r_j=(1-z^j)/h$ exactly.

### I.2. Choosing the columns at leaves and waits

As before use (G3), (E5), with $X_0=-Y_0^*$. On the list for $x$ at $i$, $Y_0$ has only three blocks of columns, for $L_i,D_i$ and the one coordinate $x_W$ at $W_i$. Suppress $i$. Write $f=Q_{x_C,L}$, $R=Q_{L,D}$, and $M$ for the diagonal of leaf exit rates. Thus $R$ is positive diagonal, $R^2=M/2$, $Q_{LL}=-M$, $Q_{DD}=-I$. Write $c_L,c_D$ for the restrictions of the unit to these lists in orthonormal coordinates. We have $c_D=R c_L$ and $f c_L=0$ since the total rate to local leaves is constant. Choose a row $g$ supported on a leaf with $g_1=0$ in Section 5's permutation notation, scaled to $g c_L=1$. Both types two and three have positive rate to this leaf.

For an individual row of the list put $X=r_j$, $G_X=(X-1)^{-1}$. Define

$$
 \begin{aligned}
 l&=-a p_j f[XI-M-G_X R^2]^{-1},\\
 L_0&=l-\frac{l(c_L-G_X R c_D)}{g(c_L-G_X R c_D)}g,\qquad
 D_0=-G_X L_0 R,\\
 R_2&=-(M+I)R,\qquad E_2=I+R^2,\\
 L'_1&=a p_j f/2,\qquad
 D'_1=-G_X\big[L'_1 R+(a/2)p_j f R+(L_0 R_2+D_0 E_2)/2\big],\\
 b_1&=-\frac{L'_1 c_L+D'_1 c_D}{g(c_L-G_X R c_D)},\qquad
 L_1=L'_1+b_1 g,\qquad D_1=D'_1-G_X b_1 g R,\\
 D_2&=a p_j f R/6,\qquad L_2=-(D_2 c_D)g .
 \end{aligned} \qquad\text{(I4)}
$$

Use the rows together to form

$$
 Y_L=L_0+hL_1+h^2L_2,\quad Y_D=D_0+hD_1+h^2D_2,\quad
 Y_W=-\kappa_i G(a p-a_0 b).
 \qquad\text{(I5)}
$$

All inverses exist for large $r$. At each order $L_j c_L+D_j c_D=0$. The leading uncorrected row $l$ is $-a p_j f/X+O(v/r)$, and its correction is $O(v/r)$ by $f c_L=0$. Also $b_1,D_1=O(v)$. Thus $Y_L=-a F^{-1}p f+O(v/r+ha)$, $Y_W=O(v)$, $Y_D=O(v/r)$ since $hr\le b_*$. The exact row identities needed below are

$$
 \begin{aligned}
 (F-I)D_0+L_0R&=0,\\
 (F-I)D_1+L_1R+(a p f R+L_0R_2+D_0 E_2)/2&=0 .
 \end{aligned} \qquad\text{(I6)}
$$

Moreover $F L_0-L_0M+D_0R+a p f$ has size $O(v)$ and is supported on the single leaf chosen for $g$. Indeed it vanishes for the rows $l,-G_X l R$ before the correction and the matrix multiplying $g$ is diagonal. The vanishing constant and the support condition serve different purposes. The former preserves stationarity and the latter confines a larger error to an allowed leaf.

### I.3. Simultaneous choice of directions and speeds

At a coupled list we impose a finite collection of rational cancellation identities. The following description fixes the number of sign coordinates without knowing the slow eigenvalues in advance. In the variable $X$ include the following strictly proper rational functions, removing constant scalar factors and the factor $p_j$ from the corresponding rows.

- Include all components of $L_0,D_0,b_1,D_1$ in (I4), and $1/(X-1)$.
- Include the components of $L_0$ after multiplication by $X/(X-1)$, and by any further power $1/X^i$ for $0\le i\le4$. Include also the components of $L_0/X^i$ in this range.
- For each function so obtained include its product with $1/(X-\lambda)$ for every slow eigenvalue $\lambda$ of $(I-H_0)/h$.

These forms suffice in I.5. Use the product of all denominators, clearing the explicit factors in (I4) even when a cancellation is possible. Take the same list across the finitely many coupled directions. The monic product $D$ has bounded roots and fixed degree $d_0$, since the number of slow eigenvalues is the number of $w,U_0$ coordinates, independent of the list length. In particular $g(c_L-G_X R c_D)$ tends to one and its possible zero is bounded. Take $n_*\ge d_0+3$.

Use $b$ of a fixed positive direction. With $\widetilde D(X)=X^{n_*-1-d_0}D(X)$ choose the unit column $p$ and a bounded column $p'$ by

```math
 \begin{aligned}
 b^*F^l\widetilde D(F)^{-1}p&=0\quad(0\le l\le n_*-2),\qquad b^*p=e_0>0,\\  (p')^*p&=1,\qquad (p')^*G b=0,\qquad
 (p')^*F^l D(F)^{-1}p=0\quad(0\le l< d_0).
 \end{aligned} \qquad\text{(I7)}
```

For the first line the Vandermonde cofactors give nonzero components of alternating sign in order of the $r_j$. The remaining scalar $`b^*p`$ cannot be zero because $`\widetilde D`$ is monic of degree $`n_*-1`$. In the second line $p$ and the $d_0$ columns with denominator $D$ are independent by polynomial degree. If $G b$ were in their span, multiplying by $D(r_j)/p_j$ in each row would give a polynomial of degree at most $d_0$ alternating sign at $n_*$ points. This is impossible. After scaling the variable to $X/r$, the polynomials $D(r y)/r^{d_0}$ approach $y^{d_0}$ uniformly on the fixed positive range of $y$. The scaled nodes are close to distinct integers for small $\gamma$ and large $r$. The same independence holds at the limits. Thus with $b$ fixed, $e_0$ stays bounded away from zero and the minimum-norm $p'$ is continuous and bounded. The magnitude of $b$ can be made small with its direction fixed without changing either normalized direction. In an uncoupled list any fixed unit $p$ suffices.

To tune the speeds include ordered slow eigenvalue candidates as extra variables in the fixed point argument of H.3. Use a common closed bounded interval enclosing the slow block with room to spare. With these variables and the $r_j$ compute (I7), then $H_0$. The new slow variables are the ordered actual slow eigenvalues of $(I-H_0)/h$, continuous even at coincidences. The fast variables update as in H.3. For small $b,\chi$ and large $r$, the bounded off-diagonal blocks and separated fast diagonal keep the slow spectrum inside the chosen interval and move the fast values by $O(1/r)$. The argument on the product of the intervals and the closed ordered simplex therefore applies. Repeated slow values simply contribute repeated factors in $D$.

In particular both $`b^*`$ and $`(p')^*`$ kill every column $t(F)p$ for the prescribed proper functions $t$. At the coupled lists this gives

$$
 \begin{aligned}
 b^*Y_L&=a_0 h f/2+O(a h^2),& b^*Y_D&=a_0 h^2 fR/6,\\
 \kappa_i b^*Y_W&=a_0 q_0,& (p')^*Y_W&=0,\qquad (p')^*Y_D=O(a h^2).
 \end{aligned} \qquad\text{(I8)}
$$

If the extra factors $1/(X-\lambda)$ were included for $t$, the column $t(F)p$ has zero projection on the slow subspace. In fact the fast coordinates of a slow eigenvector are obtained by multiplying its other coordinates by the coupling into the list and then by $-(F-\lambda I)^{-1}$. The coupling uses only the columns $b,p'$.

### I.4. Interpolating the sampled powers and their endpoint factors

We need the following extension of (H7), with the same bounds on dimensions, coefficients and counts. For $q(y)=h/(1-y)$ we can impose simultaneously

$$
 z^{bk} q(z)^i=\sum_p b_p A_p^* Z_p^{bk} q(Z_p)^i D_p,
 \qquad b=0,1,\ldots,\qquad 0\le i\le4 .
 \qquad\text{(I9)}
$$

Here $A_p,D_p$ are real unit vectors as in G.2. In particular $`\|q(Z_p)\|\le 2/L`$ for small $\rho$.

Use the dimensionless rates $l$ of H.3 and the same sequence of increments. At a rate $l'$ put $L'=l'/\tau$. Use five points

$$
 y_a=(1-h L')\exp(2\pi i k_a/k),\quad
 k_a=a\lceil c l'\rceil\lceil t/\tau\rceil,\qquad 0\le a\le4.
$$

For sufficiently small fixed $c>0$ and large $l_0$, the points lie within $\rho h L'/8$ of $1-h L'$ and are separated by a fixed positive multiple of $hL'$. The five numbers $L' q(y_a)$ are then bounded and separated since $|1-y_a|\asymp hL'$. Lagrange interpolation at $L'/r\le1$ gives bounded weights $c_a$ with $\sum c_a q(y_a)^i=r^{-i}$ for all five powers. At the initial rate use this combination, multiplying by the common sampled power there. It is important that the prescribed inverse moments already use the **final** rate $r$.

For the increment from $l$ to $l'$ use one complex upper bidiagonal matrix for each $a$ with diagonal

$$
 w_0=y_a,\qquad
 w_b=(1-hL)\exp(2\pi i(k_a+b\lceil t/\tau\rceil)/k)\quad(1\le b\le m)
$$

and superdiagonal $\delta_1 hL$, choosing an integer $m>4$ with $\beta m\ge12$. These nodes are distinct. Choose $\delta_1$ small and $l_0$ large after the dimension, so (H7) holds. Put $P_a(y)=((1-y)/(1-w_0))^4$. Its value on the matrix is bounded by a fixed constant. For any polynomial $f$, apply the top-right-entry calculation of G.2 to
$f(y^k)q(y)^i P_a(y)$. We may first subtract $f((1-hL)^k)$ from $f(y^k)$ because $q(y)^iP_a(y)$ is a polynomial of degree at most four. The only remaining nonzero nodal value is at $w_0$. Multiplication of the matrix entry by

$$
 c_a\prod_{b=1}^m (w_0-w_b)/(\delta_1 hL)^m
$$

gives $c_a q(y_a)^i[f((1-hL')^k)-f((1-hL)^k)]$. Each numerator factor has size $O(hL l^{-\beta})$, giving the coefficient decay. Sum over $a$ and telescope. Pass to real coordinates by taking real parts, incorporating $P_a$ into the input column and the complex phase into the output row and normalizing the two. Zero terms can be omitted. Using monomials $f$ proves (I9).

### I.5. Endpoint functions for the second leaf step

For each level let $`w_*=(I-Z_p)/h`$. In expressions with a scalar variable $`w_*`$ the reference value is $r$. The symbol $w$ without a subscript continues to denote the polygon contrast. For a fast row $X=r_j$ put

$$
 \psi(y)=\frac{\log(1-\gamma y)}{\log(1-\gamma)},\qquad
 c=\psi(X/r),\qquad T_w=c w_* .
 \qquad\text{(I10)}
$$

Thus $c$ is bounded above and away from zero and $c=X/r+O(\gamma)$. Retaining the whole logarithm in this coefficient lets the estimates below apply on both sides of $r=h^{-1/2}$.

Take $b_0=c_L+R c_D$ and a fixed row $g'$ with $g'c_L=1,\ g'b_0=0$, possible since $R^2$ has distinct diagonal entries and $c_L>0$. For the row of $Y_L$ in (I5) define

```math
 \begin{aligned}
 u_1&=-(1-1/(cr))^{-1}Y_L(I-b_0g'/(cr)),\\  V(w_*)&=u_1 R/T_w+(u_1 b_0)g'R/T_w^2,\\  \mathcal L(w_*)&=-(T_w-1)V(w_*)R^{-1},\\  \mathcal D(w_*)&=V(w_*)+D_*,\qquad D_*=Y_D-V(r).
 \end{aligned} \qquad\text{(I11)}
```

The inverse in $u_1$ is a scalar. These expressions are polynomials of degree at most two in $`1/w_*`$. They are applied entry by entry as matrix functions on the interpolation coordinates. The identity $`g'b_0=0`$ gives $`\mathcal L(r)=Y_L`$. Also
$`\mathcal L(w_*)c_L+V(w_*)c_D=-u_1 c_L`$,
so adding $`D_*`$ makes the combined rows annihilate the constant for every $w_*$. By (I6) and $cr=X+O(hr^2)$,

$$
 D_*=Y_D+(cr-1)^{-1}Y_LR=O(hv).
$$

Indeed the inverse changes from $(X-1)^{-1}$ by $O(h)$, and $Y_D+G Y_LR=O(hv+h^2a)=O(hv)$. Therefore

```math
 \|\mathcal L\|\le C v,\qquad \|\mathcal D\|\le C v/L,\qquad
 \|\mathcal L R+(T_w-1)\mathcal D\|\le C h L v . \qquad\text{(I12)}
```

Use the blocks $\mathcal L,\mathcal D,Y_W$ for each row, multiplied on the right by $D_p\sqrt{|b_p|}$ to obtain $Y_p$. For $X_p$ interchange the list and target indices and multiply the **same matrix functions** on the left by $`\mathrm{sign}(b_p)\sqrt{|b_p|} A_p^*`$. The interpolation matrices are not transposed. Before routing, take $`H'=H_0 P_s\otimes I+\sum_j P_j\otimes Z_p^j`$ with the projections for the present $`H_0`$. For any sampled word the interior contributes a polynomial in $`Z_p^k`$. The two endpoint factors contribute powers of $`q(Z_p)`$ of total degree at most four. They commute on that factor. Thus (I9) gives (G3) after summing the copies and using $`X_0=-Y_0^*`$. All maps kill the unit in the required direction.

We next specify some directions to which a smaller link bound applies. In (I11) replace $c$ by $X/r$, replace $Y_L$ by $L_0$, and retain only $`V(w_*)`$. At each centre let $`E`$ be the span of the images of its two coefficient matrices for $`1/w_*,1/w_*^2`$ on the fast rows. Take direct sums across centres and tensor with the interpolation coordinates when needed. Denote its projection by $P_E$. Put $A=(I-H_0)/h$ and let $J_0$ be its block from the fast coordinate space $U$ to all other coordinates. Here $U$ is the span of the original fast signs and can differ from the fast eigenspace. By I.3 we have

```math
 J_0 P_E=0,\qquad P_s P_E=0,\qquad A P_E=F P_E,\qquad
 \|(I-P_E)\mathcal D(w_*)\|\le C v\gamma/L .
 \qquad\text{(I13)}
```

For the first three identities, in the replaced formulas $cr=X$ and the factors $1/c,1/c^2$ add just powers of $r/X$. The additional factors in $u_1$ are $X/(X-1)$ and $1/X$. These are precisely the prescribed functions when multiplied by components of $L_0$. The uncoupled lists are already invariant. For the bound use $c-X/r=O(\gamma)$, $Y_L-L_0=O(v\gamma)$ and $D_*=O(hv)$ with $hL\le\gamma$. This estimate uses no inverse bound for a basis of $E$.

### I.6. Compression to the original fast rows

A bound on $H'-I$ alone would give an error of order $h v$ at the extra leaf step. We show

```math
 \left\|\left[\frac{(I-H')_{UU}}{h}
        -\mathrm{diag}_j(\psi(r_j/r) w_*)\right]\mathcal D(w_*)\right\|
       \le C h L v . \qquad\text{(I14)}
```

The subscript $UU$ denotes orthogonal compression. For every fast eigenvalue $\lambda_j=(1-z^j)/h$ of $A$, $\psi(\lambda_j/r)=j$. Since $`Z_p=I-hw_*`$ with $`\|w_*\|=O(L)`$, spectral decomposition gives

```math
 (I-H')/h=\psi(A/r)\otimes w_*+
   (A P_s)\otimes I-(\psi(A/r)P_s)\otimes w_*+O(h L^2).
```

The last term after multiplication by $\mathcal D$ is $O(hLv)$ by (I12). The two slow terms compressed to $U$ have norm $O(1/r^2)$, since $`\|P_s|_U\|=O(1/r)`$ by the separated fast diagonal, $A$ is bounded on the slow space and $\psi(A/r)=O(1/r)$ there. They kill $E$, so their contribution is at most $C v\gamma/(L r^2)\le C h L v$.

For the remaining term,

```math
 \|[\psi(A/r)]_{UU}-\psi(F/r)\|\le C\gamma/r^2 .
```

Indeed in a power of $A/r$ all products contributing to the difference contain at least two off-block factors, each $O(1/r)$. For the $`m`$th power their sum has norm at most $C_0^m/r^2$ with $C_0$ fixed. The linear coefficient cancels and the power series of $\psi$ has coefficients bounded by $C\gamma^{m-1}/m$ for $m\ge2$. Take $\gamma C_0<1/2$. Multiplication by $`w_*\mathcal D`$ costs only $`O(v)`$. This proves (I14). The estimate holds in reverse for the left factors of I.5 by the symmetry in the original indices and commutation of all functions of $`w_*`$.

### I.7. Links involving waiting letters

Use graph distance between the $C,W$ letters. Only $0,3$ have coupled fast lists, and their centres are adjacent. We use $\xi$ for arbitrarily small constants in the sense of H.4. For distinct letters at distance $d$, let $b$ be the number of endpoints in $U$ and $e$ the number in $E$, working in bases adapted to $E$ within each centre. For $b\ge1$ we have the routing bound

$$
 |H'_{ij}|\le \xi h L^{1-d}(L/r)^b\gamma^e .
 \qquad\text{(I15)}
$$

For $b=0$ the bound applies at distance at least two. We justify the needed tail estimates, including the improvement for $e>0$.

In $A$ every link of length $d\ge1$ has size $O(h^{d-1})$. For a link involving a fast coordinate the constant can be made small by the choices of $b$ in (I3) and $\chi$. Below the vector $b$ in (I3) is distinct from the endpoint count. The expansion used in H.4 gives a fast unit eigenvector, led by a coordinate at $C_i$, with tails bounded by $\xi/r^d$ at distance $d\ge1$ and $\xi/r^2$ at the other coordinates of $C_i$. There are stronger estimates at a few positions.

- From a coupled list the only direct destinations are its own $U_0$ and the opposite end's two $w$ coordinates. Thus the $w$ of its own $C_i,W_i$ require total lengths at least two and three, respectively. All $w$ coordinates at waits have tails $\le\xi/r^2$.
- The other coupled centre's $U$ coordinates have tails $\le\xi/r^3$, since the two lists have no direct edge or common immediate neighbour. Its $U_0$ needs length at least four. Indeed it is reached either through that centre's $U$ or from a $w$ at the first centre or its wait, with at least two further units of length.

These are weighted lengths, counting a factor $O(h^{d-1}/r)$ as at most $C/r^d$. The eigenvector expansion sums the longer products by the fixed-dimensional geometric bound of H.4. For $e=0$ use this bound in
$H'-H_0\otimes I=\sum_jP_j\otimes(Z_p^j-z^j I)$.
For $b=0,d\ge2$ the change is at most $\xi h/r^{d-1}$ and the old term is $O(h^d)$, giving (I15) for small $rh$. For $b=1,d\ge2$ the change and original entry satisfy the same estimates with small coefficients, hence are bounded by $\xi h L^{2-d}/r$. At distance one use the slow projection at the $U$ endpoint and the fast factors $Z_p^j-I$ as in H.4. For two $U$ endpoints at different centres only the coupled lists can interact. They have distance one and the product of fast eigenvector coordinates is at most $\xi/r^3$. Project the slow term on both sides as in H.4.

For $e>0$ use instead

```math
 \begin{aligned}
 H'-I&=-h\big[A\otimes (w_*/r)+A P_s\otimes(I-w_*/r)\big]
       +\sum_j P_j\otimes E_j,\\  E_j&=Z_p^j-I+(1-z^j)w_*/r,\qquad \|E_j\|\le C h^2 r L .
 \end{aligned} \qquad\text{(I16)}
```

The first term is zero across letters by (I13). For one fast endpoint the last sum is at most $C\xi h^2 L/r^{d-1}$, which suffices. For two fast endpoints use the product bound $\xi/r^3$. If both endpoints are in $E$, expand once more. With $\theta_j=(1-z^j)/(hr)$,

```math
 E_j=\tfrac12 h^2 r\,\theta_j(\theta_j-1)(w_*^2/r-w_*)+O(h^3r^2L).
```

On $E$ the sum of $\theta_j(\theta_j-1)P_j$ agrees with $A^2/r^2-A/r$ by (I13). Both $A$ and $A^2$ vanish between the two fast lists, since they have no common neighbour. The remaining bound $C\xi h^3 L/r$ suffices for the required $\xi' h^3 L^2$. This proves (I15). Within one centre the block from $U$ to coordinates outside $U$ has size $\le \xi h/r$, and restricted to $E$ at most $C\xi h^2 L$ by (I16). The reverse bounds are the same.

For each real coordinate of $w$ at a centre and each $U_0$ at a wait, apply the slow-space subtraction of H.4 of size $\delta\tau h$ to its projected vector. Place the new coordinates at a neighbouring centre for a $w$ and at its own parent for $U_0$. Do not subtract at $w$ on a wait. The slow additions have links of size at most $C\sqrt\delta h$ and loss comparable to $\Lambda_0 h/\tau$. Their off-site tails obey (I15). Indeed $P_s e_i-e_i$ for an old slow coordinate is a sum of fast eigenvectors times their coordinate at $i$. At distance $d\ge1$ it has size at most $\xi/r^d$, and at the original letter at most $\xi/r^2$ away from a fast endpoint. Each new letter is placed one edge from the old one. A link using one tail and shifted by an edge thus costs at most $\xi h/r^{d-1}$ at the new distance $d\ge2$. At a fast endpoint the additional required $1/r$ for $d=1$ follows from the fast projection of the old slow coordinate. All terms touching $E$ are zero by (I13). In (I14) the new $UU$ change divided by $h$ has norm $O(\tau/r^2)$ and annihilates $E$, so the estimate persists.

Here are the more precise estimates within a parent, on the original coordinates after these additions. In this display $T_{CC},T_{WW},T_{CW}$ denote entries of $T$ at that parent, multiplying the identity on interpolation indices.

$$
 \begin{aligned}
 H'_{w_C,w_C}&=T_{CC}I-\delta h\tau I+O(\xi h\tau),\\
 H'_{w_W,w_W}&=(T_{WW}-P_i)I+O(\xi h\tau^3),\\
 H'_{U_0,U_0}&=T_{WW}I-\delta h\tau I+O(\xi h\tau),\\
 H'_{w_C,w_W}&=T_{CW}I+O(\xi h\tau^2).
 \end{aligned} \qquad\text{(I17)}
$$

The same bounds apply to transposed positions. At a wait the link between $w_W$ and $U_0$ is $\le\xi h\tau^3$. From $w_C$ to the local $U_0$ it is $\le\xi h\tau^2$. To check the exponents, changes from replacing fast eigenvalues cost $O(hr)$ times the product of the two eigenvector tails. Two wait $w$ coordinates give at most $C\xi h/r^3$. At the same wait, a $U_0$ tail of order $1/r$ is paired with the **own** $w_W$ tail of order $1/r^3$, and the other fast list has only a $1/r^4$ tail at that $U_0$. Between $w_C,w_W$ the two powers are at least one and two, and between $w_C,U_0$ they total at least three. For $U_0$ itself, $hq_0=O(\xi h/r)$ and $B_{d_W,d_W}-T_{WW}=O(h^4)$ since the first three steps confined to a returning wait retain the coordinate. The slow subtractions on other coordinates use the same products with a smaller coefficient. The slow addition at a centre links to its own $w_W$ by at most $\xi h/r^3$ because the projected off-diagonal uses a $w_C$ or $U_0$ tail paired with the $w_W$ tail. Now $1/r=\tau/u$ gives (I17). Retaining the whole $T$ avoids discarding terms of order $h^2$ when the available bound is only $h\tau^3$.

### I.8. Routing to single edges and splitting a pair

Move entries at distances at least two as in H.4. Also route every interletter entry touching $U$ through an added coordinate within that endpoint's centre. Use a basis separating $E$ and its orthogonal complement within the fast space at each centre. For the link at this extra end prescribe size $hL^2/r$ and on $E$ size $h^2 L^2$. These differ by the factor $\gamma$. All other prescribed sizes are $h$. Thus (I15) is exactly the product bound for H.1. The intermediate letters on shortest routes are all centres. The additional coordinates have loss comparable to $2J h L$ and all routed links have arbitrarily small coefficients relative to the prescribed sizes. The finite dimension and frequency choices of H.4 apply unchanged with the new fixed number of initial coordinates.

There is one special edge. A $U$ list and the $w_W$ of its own wait have coefficient at most $\xi h/r^2$ by the own-wait tail and the absence of a direct link. On $E$ it is also bounded by $\xi h^2$ by (I16). Route this edge through one group at $C$. Its link to $w_W$ can have size $\xi' h$, and its link to $U$ can use $\xi' h\min(\tau,L/r)$, with the further bound $\xi' h^2 L$ on $E$. Indeed the product divided by $hL$ allows $h\min(\tau/L,1/r)$ before the small coefficient, and in the restricted case also $h^2$. These suffice since $r^{-2}\le\tau/L$ and $r\ge1$. For a route to a different parent the added groups at the $U$ and $w_W$ ends are distinct. Between them there is at least one centre edge.

Call the new matrix $H_p$. Its $U$ rows and columns have support only at the same centre. Restore the original basis in $U$. Its same-centre $UU$ blocks retain the old values, differing from $\mathrm{diag}_j Z_p^j$ by $O(\xi h/r)$ by the fast tails. The diagonal losses are comparable to $JhL$, and off-diagonals in those blocks can be made smaller than any fixed multiple of $hL$. The remaining local links from $U$ have size at most $\xi h L^2/r$, or $\xi h^2 L^2$ on $E$. In particular the weaker $O(\xi h/r)$ bounds at $w_C$ and slow additions use the improvement on $E$ from (I16) or the exact zero of (I13) as appropriate. For the estimates on $\mathcal D$ we have

```math
 \|h\mathcal L R+(I-H_p-hI)\mathcal D\|\le C h^2 L v .
 \qquad\text{(I18)}
```

Here the columns are extended by zero off $U$, before contraction with the endpoint vector. Restricting (I14) to the same-centre blocks suffices since the functions for a given parent are supported there. Together with (I12) it gives the result within $U$. Outside $U$ use
$C[h^2L^2(v/L)+(hL^2/r)(v\gamma/L)]\le C' h^2 L v$
by (I13). The same proof applies in the reverse direction. We need no commutation of the new links with $w_*$.

At a parent call the corresponding $w_C,w_W$ at a level a **pair** of groups, one at each letter. A $U_0$ at a wait will have a separate group. All further groups for signs are at centres. A final link of order $h$ to $w_W$ from a new routing coordinate could overwhelm the small probability available for an unmatched sign. Use the following arrangement for **only** the new coordinates immediately adjacent to $w_W$ on each routed edge. They are at its own centre and assigned to its paired $w_C$ group. Each new block has a link to this particular $w_W$ in only one direction, by (H2). A route between different waits uses different added blocks at its two ends.

Split each of the two signs in that $w_C$ group into the same number of equal points, one more than the number of real coordinates to be placed there. In the conditional probability within a sign use orthonormal mean-zero functions $f_j$. Write $\sigma=\pm1$ for the group's sign. Use $\sigma f_j$ for the new coordinates. Keep $f_j$ without the sign for the following last operation, performed after all other changes. Put on these unsigned functions the same internal diagonal blocks as on $\sigma f_j$, with the same rotations. For a link with the sign $\sigma'$ of $w_W$ add the same directed link on $f_j$ using in place of that sign the normalized indicator of the $w_W$ group. If its full mass is $m$, replace this indicator by

```math
 \mathbf1_{\rm group}/\sqrt m-\sqrt m\,\mathbf1_{L_i}/\pi(L_i)
 \qquad\text{(I19)}
```

to annihilate constants. The corresponding term now has factor $1+\sigma\sigma'$ and is zero for opposite signs. The correction at the leaves has density $O(\xi h)$ since the two group masses have bounded ratio, as specified in I.10.

For each added block the unsigned coordinates are connected to the previous space only in one direction. Their internal blocks do not connect different directed routes. Ordering the unsigned blocks with incoming links first, the previous space second and the unsigned blocks with outgoing links last gives a block triangular operator, with the choice of order reversed if one uses the opposite matrix convention. Every letter projection preserves these spaces. Both unit identities and all words between constants are unchanged. In the paired group itself the contributions from $f_j$ and $\sigma f_j$ cancel across opposite signs. Within each sign their common loss $2JhL$ gives positive density of order $hL$ divided by group mass on distinct points. Indeed the projection onto the mean-zero functions of the subpoints equals identity minus averaging. The errors in diagonal losses and plane rotations use a sufficiently small fraction by the frequency choice in (H4), since the number of subpoints is bounded. The other links out of those blocks use adjacent-centre entries of size $\xi h$ or the special local $U$ link of size $\xi h\tau$ just proved.

### I.9. Why the quadratic subtraction has a useful sign

Let $Z=XHY$ on the ordinary and copied sign systems. It is supported separately at each parent on $L,D$ and the four $x_W$ coordinates. This follows from the locality of the $UU$ blocks after routing. It is symmetric. In fact the same-centre $UU$ blocks before routing have symmetric first-factor coefficients times functions of $`w_*`$, including the symmetric slow subtraction. Routing preserves those blocks. With the endpoint convention of I.5 the functions commute on the interpolation factor and reversing the two target indices gives the same scalar after applying $`A_p^*,D_p`$. The ordinary term is symmetric by (I3).

Write $f$ now for the four rows $Q_{x_C,L}$ together. For any prescribed small $\rho_1>0$ we can ensure

$$
 \begin{aligned}
 Z_{WW}&=P_i(I+O(\rho_1)),&
 Z_{WL}&=(P_i/\kappa_i)(f+O(\rho_1)),\\
 Z_{WD}&=(hP_i/(2\kappa_i))(fR+O(\rho_1)),\\
 Z_{LL}&=O(P_i),& Z_{LD}&=O(hP_i),& Z_{DD}&=O(h^2v^2).
 \end{aligned} \qquad\text{(I20)}
$$

Use $XY=0$ to write $Z$ as $hY_0^* F Y_0$ on the ordinary lists minus the corresponding sum using $`(I-H_p)_{UU}`$ between the copied endpoints, with the signs of $`b_p`$ in that sum. Away from the $`D`$ columns the copy sum is at most $`C h v^2\sum_p |b_p|L\le C h v^2/\tau`$. Its ratio to $`P_i`$ is at most $`C J/u`$, small when $`U_*`$ is large after the interpolation constants. In the ordinary term make $F/(Jr)$ close to identity by first choosing $J$ large relative to the number of rows, then $\gamma$ small and $r$ large. In (I5) the column $p$ is a unit vector and $e_0 b$ is small. Thus the $WW$ and $WL$ products give the stated leading coefficients. For example $Y_W$ and $Y_L$ at leading order are $-\kappa_i v p/J$ and $-v p f_x/J$ in each list, with errors arbitrarily small relative to $v/J$. This uses the freedom to decrease $hr$ after fixing $J$.

At the $D$ endpoint, add $h Y_L R-hY_D$ to $(I-H)Y_D$ in the same signed sum, using the appropriate copied endpoint functions. This changes the total by zero because these are combinations of columns of $XY$. By (I18) the copied part then costs at most $C h^2 v^2/\tau$, or $C h^2 v^2$ with a left $D$ endpoint, using the extra $1/L$ in (I12). On the ordinary rows, (I6) gives

$$
 h[(F-I)Y_D+Y_L R]=-(a h^2/2)p f_x R+O(h^2 v+h^3ra).
$$

The error relative to $a h^2$ is $O(1/r+\gamma)$. Multiplying by the negative leading $Y_W^*$ gives the positive coefficient in $Z_{WD}$. The other two bounds use $`\|Y_L\|\le C v,\ \|Y_D\|\le C v/r`$. This proves (I20). Bounding the two $D$ contributions separately before the zero addition would lose the required power of $h$.

We check the ordinary entries before restoring auxiliary mass. Compare with (32) at $h$, redrawing the type-two and type-three signs on every move. Densities here are relative to stationary destination mass. Fixed letter factors are harmless except when matching leading coefficients. For different parents let $j$ be their square distance plus the number of steps from either endpoint to its own parent, zero for $C$, one for $W,L$, two for $D$. The positive paths in G.6 give $c h^j$, except at neighbouring parents with two type-one centre or wait endpoints, where the uniform bound is $c h^{j+2}$. Indeed the wait edges transport the coordinate, and the detour through a different type costs two extra steps. For one parent, the bounds within $C$, between $C,W$, and within $W$ are respectively $c h^2,c h^3,c h^4$ on distinct sites, in addition to any direct contribution. At $C$ to $L,D$ we have $c h^3,c h^4$ even when the leaf has zero direct rate. At $W$ to $L,D$ the corresponding bounds are $c h^4,c h^5$. Between distinct leaves or their waits the bounds are $c h^2,c h^3,c h^4$ according to the number of waits, by choosing a type common to the two permitted sets. These statements concern the positive part before the first-harmonic correction, as in G.6.

**The linear terms.** Use the rotation of the target coordinates and $Y_0 B-H_0Y_0$ together with its transpose. We detail the potentially larger errors.

- At $C$ to $L$ the first coefficient is $h(a p f+F L_0-L_0M+D_0R)$. Its $O(hv)$ residual occurs only at the leaf selected in (I4). On types two and three there is a direct strictly positive contribution there. On type one the $U$ value is $O(a)$ so this residual is $O(hva)$. The remaining errors have size $O(h^2(ra+a+v)+ha^2)=O(\epsilon h^3)$ by expansion of $B$ and the rotations.
- At $C$ to $D$ the first two orders, before rotation remainders, are

$$
 h[(F-I)Y_D+Y_LR]+(h^2/2)[a p fR+Y_LR_2+Y_D E_2].
$$

The order $h$ and $h^2$ coefficients vanish by (I6). The rest is $O(h^3(ra+a+v)+a^2h^2)=O(\epsilon h^4)$. These expansions follow from $Q_{L,D}=R$, $`(Q^2)_{L,D}=R_2`$, $`(Q^2)_{D,D}=E_2`$ and $(Q^2)_{x_C,D}=f_xR$.
- At $W$ to $L,D$ the rotated sign at the wait gives respectively
$a_0\kappa_i h^2f/2-h\kappa_i b^*Y_L$ and
$a_0\kappa_i h^3 fR/6-h\kappa_i b^*Y_D$.
Their leading terms cancel by (I8). Taylor remainders and higher powers of the angle leave $O(\epsilon h^4),O(\epsilon h^5)$, respectively, since $a\le\epsilon h$.
- Between $C,W$ use $(F-I)Y_W=-\kappa_i(a p-a_0 b)$ and $a_0=a b^*p$. This cancels the potentially large sign-to-contrast terms in both positions. The rest is $O(h^2(a+v)+ha^2)=O(\epsilon h^3)$. The unrotated sign transfer $h\kappa_i b$ and its reversed copy cancel between different types. Within a matching type the direct $h$ term absorbs them by smallness of $b$.
- At $C$ the unrotated losses on same-type signs give positive mixing, of order $Jrh$ on distinct signs of a single type. This follows by summing the Walsh projections, which give identity minus averaging there. On different types the reversed copies cancel. Since the sign count precedes the choice of $J$, the deviations from a common loss use only a small fraction of the mixing. The remaining changes have size $O(arh+h v)=O(\epsilon h^2)$.
- At $W$ the largest contrast-to-sign coefficient is $h(a_0 q_0-\kappa_i b^*Y_W)=0$. Indeed in the plane $d_W,U_0$ the original two diagonals differ by $h q_0$ and the linear shear contributes $-h\kappa_i b^*Y_W$ off-diagonal. Undoing the rotation leaves diagonal and off-diagonal changes of order $O(h a_0^2 q_0)$ and $O(h a_0^3 q_0+h^4a)$ respectively. The $h^4a$ bound uses that the $WW$ action is scalar through order three. At these orders every return via $C$ keeps the internal position. Since $`q_0=O(\|b\|^2/(Jr))`$ and $`e_0\le\|b\|`$, the first two changes involving $q_0$ use an arbitrarily small fraction of $P_i$ by choosing $b$ small.

**Subtracting $Z$.** At $W$ the sign in the first block of (E5) is minus. By (I20) the four nonconstant target coordinates lose $P_i I$ to small relative error. By (I2) the other nonconstant coordinates of the unsplit space have the same loss. The kernel of their sum of projections is the identity kernel minus one in conditional density. Thus the change adds $P_i$ between different unsplit sites. On two opposite signs of the same split site, the old negative contribution from that projection has bounded size $O(P_i)$, since types two and three each have fixed mass. The two sign diagonals $B_{d_W,d_W}-h q_0$ lose $h q_0+O(h^2)$ relative to the sign baseline $e^{-h}$. For small $rh$ after fixing $b$, this positive mixing overwhelms $P_i$ on opposite signs, and cancels between different types. For the projection estimate the error on four coordinates has size $O((\rho_1+a)P_i)$ in density because these coordinates are uniformly bounded. The higher harmonics use the exact projection identity, independently of $n$. Thus all distinct ordinary $W$ sites retain density at least $c(h^4+P_i)$.

At a given leaf let $b_\ell$ be its rate function in Section 5 before the positive parent multiplier, and $\bar b_\ell$ its strictly positive conditional average. On $W$ the four-coordinate part of $\kappa_i f$ in that column evaluates to a fixed positive multiple of $b_\ell-\bar b_\ell$, since the first edge $W\to C$ keeps the position. For the leaf's wait there is one more positive diagonal factor $R$. Hence wherever $b_\ell\le\bar b_\ell/2$, subtracting $Z_{WL},Z_{WD}$ gives positive density at least $cP_i,c hP_i$, respectively, for small $\rho_1$ and then small $a$. Elsewhere the positive $h^2,h^3$ direct terms suffice since $P_i=O(\epsilon^2 h^3/r^3)$. At $LL,LD,DD$ the remaining bounds in (I20) fit the $h^2,h^3,h^4$ margins. There is no $Z$ on different parents.

**Across parents.** At both ends of the edge $0,3$, if the two endpoints are of type one, (I3) and the links following it give the additional conditional coefficient

```math
 \sqrt2\,\chi a h^j(w(x)+w(y))+O(\chi a^3h^j)
```

up to fixed positive letter normalization. The formula uses $(p')^*p=1$ at a centre and $a_0/e_0=a$ at a wait. As in (G14) this gives the required positive margin unless both are the zero point, where a direct positive term already exists. It covers the polygon correction when $\Delta_n\le c_1\chi a$. At other adjacent parents a corrected path takes at least two extra steps. At the same or opposite parents the stated detours suffice. When an endpoint has another type, the new direct links cost at most a small multiple of the positive $h^j$.

For the terms through $H_0 Y_0$, an endpoint in $W$ could have cost $O(\chi v)$ times the power for a link from the centre. Such a term at the other parent's $w$ vanishes exactly by $(p')^*Y_W=0$. At $L,D$ the respective factors are $O(v),O(a h^2)$ by (I8), enough for the one or two extra edges there. In $Y_0 B$ any movement to another parent must first return from $W,L$ or $D$ to the original centre. When both endpoints are type one, the rotated $U$ at a centre adds an extra factor $O(a)$ on top of $O(v h^{j+1})$. Direct changes to the two phase coordinates on type-one endpoints have relative size $O(a^2)$ because the unrotated signs vanish there. These bounds fit even the $h^{j+2}$ margins. On other pairs the direct power is sufficient. This completes the comparisons of the ordinary linear terms and $Z$.

### I.10. Group means and a common group at each centre

Use the three copies of H.2 with masses as in (H10), and put $s_0=\sum_p\nu_p$. Conditional on a letter, use masses $\tau\nu_p,\nu_p,\nu_p$ except at a paired group on $W$, where all three are multiplied by $(1+\zeta\tau^2)^2$ with $\zeta>0$ small. Only the first copy carries the signs. Use one group with equiprobable signs for each real coordinate of $H_p$, subject to the split inside a paired group of $C$ in I.8. A group without a sign has one site. At a wait the only groups are paired groups and separate groups for $U_0$ when present. At a centre the groups other than the paired ones are the slow additions and the fast ones ($U$ and the fast additions outside the paired groups). Pad each category as necessary with groups without signs to have the same counts and matching indices across levels. The bounds on these numbers precede the choice of all constants controlling the entries. Add at each centre **one** further group common to the levels, of mass $\tau s_0$. Use the basis of G.4 at each letter with its own ordinary mass $\mu_0(x)=1-\sigma_x$. We have

$$
 \max_x\sigma_x\le C s_0,\qquad \sum_p (1+l)^6\nu_p\le C C_*\epsilon^2\eta^2 .
 \qquad\text{(I21)}
$$

The symmetric matrix $C_m$ on the group means is the same in each of the three copies, with the common group connected only to their $q$ direction in (H5). Unless specified otherwise, all couplings are at the same level in the same copy. We specify orthonormal entries in both directions.

- Within a letter $x$ put $T_{xx}I+h W_x$. In $W_C$ use diagonal $-\lambda\tau$ at a paired group, $-\lambda/\tau$ at every fast or slow group, and $`-\kappa_*/\tau`$ at the common group, before the zero-row-sum additions below. In $`W_W`$ use diagonal $`\alpha_W\tau^3/2`$ at a paired group and $`-\lambda\tau`$ at a separate group. Here $`\lambda,\kappa_*>0`$ are small and $\alpha_W$ is specified below.
- At $C$ put $c_1\tau$ between any two different groups involving a paired group, and $c_1/\tau$ between a slow group and another slow or fast group. The common group is handled separately. At $W$ put $c_1\tau^3$ between different groups involving a paired group and $c_1\tau$ between separate groups. Within all fast groups of $C$ put the complete symmetric mixing with off-diagonals $c_f L$ and zero row sums, including the negative diagonal. Add a further such mixing on fast additions only, with coefficient $c_2 J L$, and on slow additions only, with coefficient $c_2\Lambda_0/\tau$. These additions to $W_C$ preserve the common direction of the fast groups.
- Between neighbouring centres use $c_3 h$ at all pairs of groups at the same level and copy, adding $h\sqrt{d_i d_j}/12$ at corresponding paired groups. Between $C_i,W_i$ use $c_4 h\tau^2$ when either group is paired and $c_0 h$ otherwise. At corresponding paired groups add $(1+\zeta\tau^2/3)T_{CW}$.
- From the common group at $C_i$ to each local paired group of $C_i$ and $W_i$ use respectively

```math
 h B_C\sqrt\tau\sqrt{\nu_p/s_0}\,q_j,\qquad
 h B_W\tau^{3/2}\sqrt{\nu_p/s_0}\,q_j \qquad\text{(I22)}
```

for copy index $j$. No other off-diagonals are used.

The subspace given by coefficients proportional to $\sqrt{\nu_p/s_0}$ across levels and to $q$ across copies, constant across the fast groups within each centre, together with the four common group means, is invariant. Indeed the fast mixing kills that common direction and every coupling from other categories to a fast group at that level has the same value. All remaining entries other than (I22) are independent of the level in this restriction. It has bounded dimension and $`\|C_m-I\|\le C h/\tau`$ there. This explains why the fast group **mean** loss outside the mixing uses $\lambda/\tau$ instead of a multiple of $L$.

In each common group take equal masses on $2+\dim D_i'$ sites and decompose the conditional mean-zero space into a unit line $e_i$ and $D_i'$. Use the triangular matrix (G11) with $C=C_m$ and $C_L=(1-Kh/\tau)I$. Take $V_i$ supported on the paired means with coefficients (I22) using smaller $c_C,c_W$ in place of $B_C,B_W$. Use (G12) on the invariant restriction above with the lines adjoined. Explicitly use the conjugate nodes
$(1-Kh/\tau)\exp(\pm2\pi i b\lceil t/\tau\rceil/k)$.
Their mutual separation is at least $c h/\tau$ for the fixed frequency list and they have equal $`k`$th powers. The triangular restriction has real eigenvalues. The determinant and adjugate calculation of G.5 gives $D_i'$ of bounded dimension and uniformly bounded $A_i,B_i'$ with $A_i^*B_i'=1$ and $H_m^k B_i'$ on its own line. Only the restriction is needed because $V_i$ belongs to it. Fix $K$ large relative to the dimension and frequency bounds and take $c_C,c_W$ sufficiently small relative to $B_C,B_W$ after the vector bounds are known.

Set $\phi_i=\mathbf1_{W_i}/\pi_{W_i}-\mathbf1_{C_i}/\pi_{C_i}$ and add the shear maps

```math
 X_m=\omega\tau\sqrt{\tau s_0}\sum_i\phi_i e_i^*,\qquad
 Y_m=-\omega\tau\sqrt{\tau s_0}\sum_i B_i'\phi_i^*
 \qquad\text{(I23)}
```

for small fixed $\omega>0$. By G.5 this preserves (G3) and $X_m H_m Y_m=0$. The sign and mean systems are different summands in $H$. In (E5) we gain the term
$\omega\tau\sqrt{\tau s_0}\sum V_i\phi_i^*$
and its transpose. Omitting the common subtractions of the group basis for the moment, a paired group sends additional probability to the whole of $W_i$ and subtracts the same amount towards the whole of $C_i$. Its row changes are

$$
 h\alpha_C\tau^2\quad\text{at }C_i,\qquad
 h\alpha_W\tau^3\quad\text{at }W_i,\qquad
 \alpha_C=\frac{\omega c_C}{\sqrt{\pi_{C_i}}},\qquad
 \alpha_W=\frac{\omega c_W}{(1+\zeta\tau^2)\sqrt{\pi_{W_i}}}.
 \qquad\text{(I24)}
$$

These follow by evaluating the first term of $g_a$ in G.4 and using $q_j/\sqrt{\mu_{p,j}}=1/\sqrt{\nu_p}$ for the three unmodified masses $\mu_{p,j}$. The transpose adds equal stationary density in the reverse positions. The factors in (I24) are bounded above and below by positive constants after their choices.

### I.11. Entry bounds for the group means

Use density times $\sqrt{\pi_x\pi_y}/h$ between letters $x,y$. At $x=y$ first subtract $T_{xx}I$ on the whole letter when considering distinct sites. The constant block before division by $h$ is at least $T_{xx}$, and at a parent and its wait at least $T_{CW}$. To see this, retain in the positive path expansion only the centre and wait moves transporting the polygon distinction. The constant transition includes all types, with the same holding and wait factors and larger centre-edge coefficients.

For a group-mean block with entries $h M_{ab}$ after this subtraction, write
$r_a=\sum_b M_{ab}\sqrt{\mu_b/\mu_a}$ with the corresponding conditional masses, and let $r_b'$ use the transpose. At auxiliary groups $a,b$ the normalized contribution is

$$
 \frac{M_{ab}}{\sqrt{\mu_a\mu_b}}
 -\frac{r_a}{1+\sqrt{\mu_0(y)}}-\frac{r_b'}{1+\sqrt{\mu_0(x)}}
 +O\left(\sum_a\mu_a |r_a|\right).
 \qquad\text{(I25)}
$$

With one auxiliary endpoint $a$ it is $-r_a/\sqrt{\mu_0(y)}$ plus the same last error. With both endpoints ordinary only that error remains. These are the expansions of the two group basis factors. The error bound also follows using the other letter's transposed row sums. It is $O(s_0/\tau)$ within $C$, $O(s_0\tau)$ within $W$, and $O(s_0)$ on an edge. The fast mixing has zero weighted row sum. The omitted common subtractions from (I24) cost at most $C s_0\tau^2$ for a $C$ row and $C s_0\tau^3$ for a $W$ row. Since $s_0\le C C_*\epsilon^2 h^2\tau^2$, these errors are small even on the scales $\tau^3$ within $W$ and $\tau^2$ between $C,W$.

We specify the available positive bounds before the first term in (I25), using the gains in (I24).

- Inside $C$, at a paired group $-r_a$ is at least $3\lambda\tau/4$ for small $c_1,B_C$. The common group's contribution to $r_a$ is exactly $B_C\tau$. The other groups give $-r_a\ge c/\tau$, including the common group where the sum from (I22) is $O(B_C)$ against the loss $\kappa_*/\tau$. Take $\alpha_C$ small compared with $\lambda$. A paired endpoint then gives at least $c\tau$ and an unpaired endpoint at least $c/\tau$.
- Inside $W$ a separate group gives at least $c\tau$. At a paired group the positive row sum is at most $(\alpha_W/2+C c_1)\tau^3$, paid by the $\alpha_W\tau^3$ increase of (I24). Take $c_1$ small compared with the lower bound of $\alpha_W$. This leaves $c\tau^3$. In both same-letter comparisons, two auxiliary endpoints use nearly half the row costs from each side in (I25) and the full gains or losses from both. The choices fit also with the doubled losses at $C$.
- On $C_i,W_i$ let $T'=T_{CW}/h=\kappa_i+O(h)$. At a paired group the two row costs are

$$
 T'(1+\zeta\tau^2/3)(1+\zeta\tau^2)+O(c_4\tau^2),\qquad
 T'\frac{1+\zeta\tau^2/3}{1+\zeta\tau^2}
      +O((c_4+B_W)\tau^2).
$$

The contributions from (I24) in the units of (I25) are $+\alpha_C\tau^2/\kappa_i$ at the centre and $-\kappa_i\alpha_W\tau^3$ at the wait. Choose $\zeta$ sufficiently small relative to every $\alpha_C/\kappa_i^2$, then $B_W,c_4,\alpha_W$ sufficiently small relative to $\zeta$. Against $T'$ both one-sided comparisons leave $c\tau^2$. If both groups are paired, the average cost is bounded by $T'+O(\zeta\tau^2)$ and the sum of the two changes still suffices. If an auxiliary endpoint is unpaired, its row cost is small, including $O(B_W\tau)$ at the common group. With the other endpoint ordinary or auxiliary the margin is then at least a positive constant.
- On adjacent centres the constant coefficient is $\sqrt{d_i d_j}/6+O(h)$. The row cost at any group is at most $\sqrt{d_i d_j}/12+C c_3$, leaving a fixed positive margin for small $c_3$. Other letter pairs have no group-mean edge. If one endpoint is auxiliary the constant transition supplies at least the power of $h$ for the shortest path between the letters, in the original density units. In particular each individual leaf has positive mean incoming rate from its centre.

The first term in (I25) covers the sign entries inside the indicated blocks. Here are the comparisons that involve smaller margins.

Inside a paired group opposite signs use the difference of the mean and sign diagonals. By (I17) this is at least $c h\tau$ at $C$ when $\lambda$ is small relative to $\delta$, and at least $c h\tau^3$ at $W$ by the extra $\alpha_W h\tau^3/2$ on the mean. In either case divide by the group mass. For the subpoints of one sign at $C$ use the mixing in I.8. The same-letter links to another paired group or a separate group at $W$ cost at most $\xi h\tau^3$, and separate groups have the larger diagonal loss and the $c_1 h\tau$ links available. At $C$ the links from a paired group to other groups of that letter cost at most $\xi h\tau$, including the special link of I.8. At the other groups the fixed small mixing coefficients cover the plane rotations by large $J,\Lambda_0$, and cover the remaining $\xi hL$ entries between fast groups. Their total diagonal cost stays a small fraction of the sign losses by choosing $c_f,c_2$ sufficiently small relative to the reciprocal of the number of groups. Choose $c_1$ also small so that $c_1/\tau$ entries fit the other row and diagonal margins.

Between corresponding paired groups of $C,W$ the mean exceeds $T_{CW}$ by $\zeta\tau^2 T_{CW}/3$. This covers the error in (I17). On like signs the leading terms add, and therefore cover the directed changes from (I19), of order $\xi h$ before division by the geometric mean of group masses. Across unlike signs (I19) makes that change exactly zero. On other edges from a paired group to its parent's other letter use $c_4 h\tau^2$. The $w_C,U_0$ bound and the bounds for slow additions to $w_W$ were proved after (I17). All routes needing larger links to $w_W$ use the split inside its own paired group. Edges involving a separate $W$ group and an unpaired $C$ group have the larger $c_0 h$ entry, including the case of the $O(\sqrt\delta h)$ slow addition. Across neighbouring centres, corresponding paired entries have coefficient $\sqrt{d_i d_j}/18+O(h+1/r)$ after division by $h$. The other entries use small fractions of $c_3 h$ by (I15) and small $\delta$.

Finally the common group has internal mean-zero loss $K h/\tau$ up to a rotation bounded by the fixed frequency list times $h/\tau$. With $K$ large the within-group distinct-point margin is at least $c K h/\tau$ divided by its group mass. In (G11) the links through $V_i$ to paired group means cost at most a fixed constant times the entries in (I22) with $c_C,c_W$ in place of $B_C,B_W$, before normalizing the endpoints. Their common subtractions in density have bounds $C c_C h$ to $C$ and $C c_W h\tau$ to $W$. For example the first estimate uses
$`\sum_{p,j}\sqrt{\nu_p/s_0}\,q_j\sqrt{\nu_p}q_j=O(\sqrt{s_0})`$
and division by the common group's $\sqrt{\tau s_0}$ after the factor $\sqrt\tau$ in (I22). Choose $c_C,c_W$ small relative to $B_C,B_W$ and the positive backgrounds. There is no use of a small waiting-pair margin at a common endpoint.

### I.12. Completing the step

Assemble the ordinary and signed blocks and the common-group system by (E5). Add H.2 directly to this step. The $q$ direction already couples to the common group and its associated coordinates, but the other two directions have remained independent identical copies. Write $c_i,w_i,l_i,d_i'$ for the indicators of $C_i,W_i,L_i,D_i$, each divided by the total probability of that set. Each now has mean one. Use the following rows in the map of H.2, with fixed small positive $\alpha,\alpha'$.

- At **all** centre groups of level $p$ use $\alpha h^2\sqrt{\nu_p}(d_i'-l_i)^*$.
- At fast groups outside the paired groups add $\alpha h\sqrt{\nu_p}(l_i+w_i-2c_i)^*$.
- At paired centre groups add $\alpha' h\tau^2\sqrt{\nu_p}(w_i-l_i)^*$.

They act on letter constants, and the common subtractions cancel by (H5). In the first copy at every centre group both directions acquire positive density of order $\alpha h^2/\sqrt\tau$ to each leaf's wait. The cost at a local leaf fits its $h$ margin since $h\le\tau$. At a fast group outside the pairs we gain order $\alpha h/\sqrt\tau$ to local leaves and the parent wait, at a cost within the $h/\tau$ same-centre background. A paired group gains order $\alpha' h\tau^{3/2}$ to the parent wait at cost $O(\alpha' h\tau^{3/2})$ to local leaves. In the other two copies the magnitudes are bounded by $C\alpha h^2$, $C\alpha h$, $C\alpha' h\tau^2$ for the respective operations. Take these constants small enough for the margins in I.11. In particular the last term uses the $h\tau^2$ margin even at a paired group facing an ordinary waiting site. Finally add the one-direction links (I19), whose compensating terms at the leaves cost at most $C\xi h$. The triangular arguments in H.2 and I.8 give preservation of sampled words and both unit identities.

Here are the remaining estimates for (E5). Bounds on auxiliary sites include their actual normalization by the square root of their mass.

**First-copy signs.** On $U$ the endpoint functions of I.5 are bounded in magnitude by

```math
 C\sqrt\tau/(\sqrt{C_*}\,l)
 \qquad\text{(I26)}
```

by (H10) and (I12), with an additional $1/L$ at the $D$ columns. At an auxiliary endpoint only the local $U$ pairs carry these maps directly. The linear terms use $B-I$ and $H_p-I$ because the identity terms cancel. To local $D$ the relevant terms are (I18) and a Taylor remainder $O(h^2v)$ before the $\sqrt{|b_p|}$ factor. Indeed the $L,D$ step is $h R+O(h^2)$ and the $D,D$ step $(1-h)I+O(h^2)$. From $x_W$ to $D$ takes three edges. Thus the changes there have density at most $C h^2/(\sqrt{C_*}\sqrt\tau)$ after normalization, including rows outside $U$ in the same letter. This is paid by the first gain above.

For a fast group outside the pairs the $O(hL)$ bound at $U$ times (I26) gives $`C h/(\sqrt{C_*}\sqrt\tau)`$ to local $`L`$ or $`W`$. To its own $`C`$ the same upper bound fits the larger same-centre background. At a slow addition the $`U`$ link is at most $`\xi h/r`$ and there is no direct endpoint map. At a paired $`C`$ the $`w_C`$ or split-group link to $`U`$ is at most $`\xi h\tau`$. The latter costs at most $`C h\tau^{3/2}/\sqrt{C_*}`$ to the local $W$, the reason for the last gain above. The $x_W$ column vanishes on auxiliary sites of $W$. To local $L$ the $h$ margin suffices for these two categories. At other parents only the $B$ terms occur for these auxiliary endpoints. Each uses at least the necessary number of edges by the location of the $L,D,x_W$ columns. The reverse estimates use the left form of (I18). All fit by taking $C_*$ sufficiently large after the margins are fixed.

**Common group.** The pointwise size of (I23) on the internal common coordinates is at most $C\omega\tau$. After the gain (I24) the remaining linear terms there cost $O(\omega h)$ towards the local centre and its wait, using $O(h/\tau)$ for the internal change. From another letter the number of edges to the support of $\phi_i$ is at least its distance to $C_i$ unless it is the local wait itself. Thus the bound is $C\omega h^j$ at the other letters of distance $j$. The same estimates hold for the transpose term. The common endpoint has an unpaired margin and $\omega$ can be chosen before $\zeta$.

**Higher orders.** The term $-YXHY=-YZ$ vanishes on the common group because $\phi_i$ is orthogonal to the $L,D,x_W$ columns. The remaining rows are $U$ rows. With (I20) the change at ordinary endpoints is at most $C v P_i$ to $W,L$ and $C h v P_i$ to $D$, and at auxiliary endpoints one can replace the factor $v$ in these bounds by (I26). Here $h^2v^2\le C hP_i$. All fit the preceding margins since $vP_i\le C\epsilon^3 h^4/r^5$.

For $Y(XH-BX)$ the left endpoint is a $U$ or common-group internal coordinate. For clarity we separate the possible right endpoints.

- In the sign system with an auxiliary right endpoint the $XH$ part after subtracting $X$ uses the local $U$ links. Its magnitude before the left factor is at most $`C h/(\sqrt{C_*}\sqrt\tau)`$ on fast additions and $`U`$, and at most $`C h\tau^{3/2}/\sqrt{C_*}`$ on paired or slow groups. The $(B-I)X$ part has a right endpoint only at $U$, with the ordinary powers of $h$ for its letters. Multiplication by the left factor $Cv$ or (I26) costs at most $C h/C_*$ with two auxiliary fast sites, and uses a small fraction of the $h\tau$ same-letter margin with a paired right endpoint. These estimates do not require the two auxiliary levels to agree.
- With an ordinary right sign endpoint the local $UU$ term is $O(vrh)$ before the left factor, and links to a local $U_0$ or to another parent's $w$ are $O(vh^j)$ for distance $j$. This includes the off-centre quadratic term arising as in H.6. In the remaining part the ordinary $B-I$ factor again costs at most $O(h)$ locally and $O(h^j)$ on other parents. An auxiliary left factor here occurs only at a fast group outside the pairs, which has the stated large margins to its centre and wait.
- Between the mean and sign systems $YXH$ has no cross terms by the orthogonality of $\phi_i$ to the sign maps' target columns. In $YBX$ the mixed terms thus have $B-I$ locally and the appropriate $h^j$ factor across different centres. Only the common group and $U$ support these factors. Within the common system the $O(h/\tau)$ factor from the internal matrix between the two $O(\omega\tau)$ amplitudes costs $O(\omega^2 h\tau)$. For an endpoint at a paired group the row of $X_m H_m$ on its means is exactly the gain term of (I24) before multiplying by $Y_m$. The product with $Y_m$ costs at most $C\omega^2\tau h$ to a paired $C$ and $C\omega^2\tau^2 h$ to a paired $W$, and its other endpoint is always common. It never consumes a small margin between paired sites alone.

For ordinary pairs the quadratic estimates reduce to $O(h r v^2)$ within $C$, $O(h v^2)$ to the local $W$ from the $U,U_0$ link and $O(v^2 h^j)$ across different parents for the distance $j$ between their centre or waiting letters. These fit $h^2,h^3,h^{j+2}$ respectively. There is no quadratic change on two ordinary waiting sites. The same bounds control the asymmetric parts, since the earlier ordinary terms including (I20) are symmetric.

### I.13. Restoring mass and summing the costs

Restore the actual fraction of ordinary points at each letter. For ordinary pairs use the rescaling argument of G.6. Subtract $T_{xx}I$ in a single letter before comparing off-diagonals. Keep all positive polygon products with their new scale and subtract only the extra constant term. With $\sigma=\max_x\sigma_x$ the resulting adverse changes, including group means, are bounded as follows.

- Within $C$ the bound is $C\sigma h/\tau$ by (I25). Between $C,W$ and on other edges it is $C\sigma h$. At other parents each additional edge costs a further factor $h$. Since $\sigma\le C C_*\epsilon^2h^2\tau^2$, these fit the $h^2$ and $h^3$ local margins and even the two-extra-edge bounds across parents.
- Within $W$ the group-mean cost is $O(\sigma h\tau)$ by (I25). The constant remainder after the common identity costs at most $O(\sigma h^2)$, which is smaller. By (I2) and (I21), $\sigma h\tau/P_i\le C C_* J/u$, small after increasing $U_*$. This is where the additional positive $P_i$ on every distinct ordinary pair within $W$ is needed. From $W$ to $L,D$ the changes are $O(\sigma h^2),O(\sigma h^3)$ and fit the original $h^4,h^5$ margins.
- The common subtraction of the $V_i$ terms in (I24) has already been included in these bounds. Both the changes of normalization on the symmetric terms and the ordinary-to-ordinary contributions of those means are symmetric. The three-copy and final unsigned additions vanish on ordinary pairs.

True diagonal entries retain probability $1-O(rh+h)$ on ordinary sites, $1-O(h L)$ at first-copy sites and $1-O(h/\tau)$ at common sites. At the other copies the bound $1-O(h L)$ suffices. These follow by multiplying the same-letter diagonal loss in density by the site mass, with the original no-jump path retained. The split group uses a bounded number of subpoints. Taking $rh$ sufficiently small therefore gives positive diagonals. All other entries were compared in both directions with the same positive bounds. In particular paired sites with **opposite** signs use the excess of the group mean over the transported sign, whereas those of the same sign use their sum. The correction (I19) is zero in the smaller of these two comparisons. Thus on pairs involving an auxiliary point both directional densities are within fixed factors of one another.

The first copies and the common groups cost at most

$$
 C h\left(\sum_p \tau\nu_p L+\tau s_0/\tau\right)
 \le C C_*\epsilon^2 h\eta^2
$$

in one-step entropy production by (I21), the exit bounds and the bounded ratios. In the other copies the fast mean motion is symmetric. Away from the sites already counted, the mean contribution of (I24) is symmetric and all remaining directional differences at those copies are from the direct additions of H.2. The integral of their absolute difference per point is $O(h)$. The cost is at most $C h s_0$. On ordinary pairs, use the squared difference divided by the smaller density. With the bounds in I.12 it suffices to check

$$
 \frac{(hrv^2)^2}{h^2},\qquad
 \frac{(v^2h^j)^2}{h^{j+2}}\ (j\ge1),\qquad
 \frac{(v P_i)^2}{h^4}.
$$

Each is at most $C\epsilon^2 h v^2$ for $\epsilon\le1$, by $v=\epsilon h/r^2$, $r\ge1$. Summing the stationary mass products preserves the bound independently of $n$. Thus total entropy production per step is at most $h\eta^2$ for sufficiently small $\epsilon$.

For clarity, constants may be fixed in the following order. Fix $\beta$ and the degree four used in (I9), then $`n_*`$ and the uniform bounds on all dimensions, subpoints and frequency indices. First specify the desired small relative errors in (I20) using the finitely many positive mean leaf rates. Choose $`J,\Lambda_0,K`$ large enough for the sign mixing, the leading terms of (I20) and the required rotation bounds. The small coefficients of the mixing on additions and the intercentre and unpaired edge coefficients can be set from the dimension bounds first. Take $`\delta`$ small for those edges, then $`\lambda`$ below the diagonal margin. Fix $`\kappa_*`$ small. Choose $B_C,c_C,\omega,\zeta,B_W,c_W$ successively small as in I.10–I.11, using the lower bounds in (I24) to choose $c_1,c_4$ and then $\alpha,\alpha'$. Next take the vector $b$ small, then $\chi$ small and positive, then the relative error $\rho$ in (H7) small and $l_0$ large. The arbitrarily small routing factors are available after these fixed choices by H.1 and I.7. Take $`C_*`$ large for the pointwise inequalities, $`U_*`$ sufficiently large and $`b_*`$ small for the comparisons in (H1), including (I20), and finally choose $`\epsilon`$ and the upper bound on $`h`$ small enough. Bounds involving $`C_*`$ in the cost multiply $\epsilon^2$.

The resulting step preserves every sampled word by (I9), (H3), (G3), the invariant lines of (I23) and the two triangular operations. It preserves the unit on both sides. Take $n$ a sufficiently large fixed multiple of $N_1$ for (G15) as in H.7. The number of states is $O(n+1+u^\beta)$. The total auxiliary entropy is $O(\eta^2(1+|\log\eta|))$ by (I21) and the decay of $|b_p|$. Since each centre and wait has ordinary fraction $1-O(\eta^2)$ and conditional fraction $\gamma_{\rm pol}/3$ on its polygon, the total polygon mass is $B_c/12+O(\sqrt h+\eta^2)$. There are only boundedly many other ordinary sites. The entropy upper bound and the power-condition assertion follow as in H.7, proving Theorem M. $\square$

### I.14. Five inverse moments in a finite example

Take $k=8,\ t=\tau=1,\ h=1/8$ and rates $1,2,3$. Their radii are $7/8,3/4,5/8$. This uses the smallest power of two with at least five distinct rotations, and two successive rate increments so that the intermediate radius also has to cancel. For each radius take the five rotations with indices $0$ through $4$. The target reciprocal is $q(5/8)=1/3$. Use the initial five scalar weights and at each subsequent radius the construction of I.4 with $m=5$, frequency increments one and superdiagonal $h L/2$ for the preceding rate $L$. These sizes demonstrate the interpolation identity independently of the small relative norm required for positivity.

The routine **inverse_moments** works with four rational coefficients in the basis $1,\zeta,\zeta^2,\zeta^3$ for $\zeta=\exp(2\pi\mathrm i/8)$. It uses $\zeta^4=-1$ and computes reciprocals by multiplying by the other three embeddings and dividing by the rational norm. For each triangular step it applies $P_a(Z)$ to the last coordinate, repeatedly solves $(I-Z)c_{\rm next}=h c$ and computes the first coordinate after the specified number of actual step multiplications. All four coefficients of the result are compared with those of $(5/8)^j/3^i$ for every $0\le i\le4$ and $j=0,8,16$. These fifteen comparisons test both the sampled powers and the extra inverse factors at the ends of the word.

[Continue to Appendices J–K](PROOF-7.md)
