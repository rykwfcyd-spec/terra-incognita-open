# Appendix H

[Sections 1–8](PROOF.md) · [Sections 9–13](PROOF-2.md) · [Appendices A–D](PROOF-3.md) · [Appendices E–G](PROOF-4.md) · **Appendix H** · [Appendix I](PROOF-6.md) · [Appendices J–K](PROOF-7.md) · [Appendices L–O](PROOF-8.md)

## Appendix H. Short observation intervals for the 52 names

The constants in G.2 and G.5 used a positive lower bound on the time between observations. We now allow it to decrease to zero. The difficulty is that changing a sampled power without changing the corresponding one-step entry can require an internal motion at rate at least of order $1/t$. Allocating the same mass to all parts of that motion would give the wrong entropy production bound.

**Theorem L.** For the 52 names, uniformly for $0< t\le T_0$ and $h+\eta\to0$ in Appendix F, the entropy and tail bounds (F2) are sharp up to $O(1)$ in entropy and $o(1)$ in mass outside a bounded set. The state bounds (G1) hold. Thus for every angle with the power lower bound on rational approximation in Theorem K the minimum state count has order $N_1$ of (F1).

Use the time unit $\tau=\min(t,1)$. All sampled powers below use the actual integer $k=t/h$. It will be convenient to keep this convention also when $t>1$. Outside the range

```math
 r=\sqrt{h/(\tau\eta)},\qquad u=\tau r\ge U_*,\qquad rh\le b_*
 \qquad\text{(H1)}
```

with fixed large $`U_*`$ and small $`b_*>0`$, the conclusion already follows from Appendix F. Indeed $`u< U_*`$ gives $`h\tau\le U_*^2\eta`$, and $`rh>b_*`$ gives $`\eta< h^3/(\tau b_*^2)`$. Include $\eta=0$ in the latter case. In (H1) put

$$
 a=\epsilon h/r,\qquad v=a/r=\epsilon\tau\eta,\qquad z=1-rh .
$$

Here $\epsilon$ is small, $h/\tau=rh/u$ is small, and $\eta\le h\tau$. The argument of $\mathcal A_\alpha$ in $N_1$ is comparable to $h/r$. We continue to seek (G15). We give the details of two algebraic operations because they will preserve **all** sampled words even if a new coordinate is assigned to another observed letter.

### H.1. Moving an entry through another letter

Let the original signed transition be $I+xA$ with $x>0$ small and $A$ a bounded real matrix of fixed dimension $d$. Suppose we wish to subtract $xT$ with $T=\theta uv^*$ of small norm, $u,v$ real unit vectors in this paragraph. Choose $2d$ distinct nonreal numbers $\zeta_j$ in conjugate pairs, separated from the spectrum of $A$, at which $f(w)=(1+xw)^k$ takes a common value $c$. Assume uniform bounds on their magnitudes and positive lower bounds on their separations from one another and the spectrum. Write

$$
 p(w)=\det(wI-A),\quad Z(w)=\prod_j(w-\zeta_j),\qquad
 \rho(w)=\theta v^*(wI-A)^{-1}u,\qquad
 q(w)=Z(w)-p(w)^2\rho(w).
$$

The last polynomial is monic of degree $2d$. For small $|\theta|$ it has simple roots $d_j=\zeta_j+O(|\theta|)$, one near each specified point, by the implicit function theorem, uniformly by the separation and norm bounds. The strictly proper function

$$
 g(w)=1-p(w)^2/q(w)=\sum_j c_j/(w-d_j)=b^*(wI-D)^{-1}a
$$

has bounded residues by the same separation. Realize $D$ by multiplication by the upper-half-plane roots on real two-planes, taking the input in each plane to be one and the output to be twice the real part after multiplication by its residue. This gives bounded $a,b$. For any nonzero real $l$ set

```math
 U=l u b^*,\qquad V=(\theta/l)a v^*,\qquad
 L=\begin{pmatrix}A-T&U\\V&D\end{pmatrix}.
 \qquad\text{(H2)}
```

The new step is $I+xL$. The links can thus be balanced or made unequal while keeping the product of their size bounds of order $x^2|\theta|$.

We claim that after assigning the added coordinates together to **any one** letter, compression of every word in $(I+xL)^k$ and the new letter projections to the old coordinates gives the corresponding word for $(I+xA)^k$. First, the rank-one determinant formula gives

$$
 \det(wI-L)=p(w)q(w)\big(1+(1-g(w))\rho(w)\big)=p(w)Z(w).
$$

Solve $YA-DY=V$ and $AX-XD=U$, possible by spectral separation. Then $UY=XV=T$ and $XY=0$. In a complex eigenbasis of $D$ the first identities use $g(A)=I$. The last applies to $T$ the sum
$\sum_j c_j(A_l-d_j)^{-1}(A_r-d_j)^{-1}$
for left and right multiplication by $A$. This is the negative divided difference of $g$. At an eigenvalue of algebraic multiplicity $m$, $g-1$ vanishes to order at least $2m$. At two distinct eigenvalues of multiplicities $m,n$, all partial derivatives of orders below $m,n$ in the respective variables therefore vanish in that divided difference. At equal eigenvalues all derivatives of total order at most $2m-2$ vanish. Expanding on pairs of Jordan blocks proves the assertion.

For $`G=\left(\begin{smallmatrix}I\\Y\end{smallmatrix}\right)`$ and $F=(I,X)$ we have $LG=GA$, $FL=AF$ and $FG=I$. The restriction of $L$ to $\ker F$ has the distinct eigenvalues $\zeta_j$. Hence

$$
 f(L)=c I+G(f(A)-cI)F . \qquad\text{(H3)}
$$

With $E'$ an extended letter projection and $E$ its original part, $F E'G=E$ since $XY=0$. Also $R E'G=F E'R^*=E$ for the coordinate restriction $R$. Expand (H3) throughout the word, multiplying consecutive projections first. The compressed word identity follows. This proof also works if (H2) is applied to a reducing subspace of the old transition and extended by the identity on the other coordinates in $G,F$. The intervening letter projections need not preserve the subspace.

Here and below use $x=hR/\tau$, with dimensionless $R\ge1$, and take

$$
 \zeta_j=\frac{(1-\Lambda x)\exp(\pm2\pi i b\lceil R\rceil\lceil t/\tau\rceil/k)-1}{x}
 \qquad\text{(H4)}
$$

for distinct positive integers $b$. For a bounded number of applications choose disjoint frequency indices $b$ at each use with the same $R$. The real parts equal $-\Lambda+O(x)$, and the imaginary parts are bounded and separated, since $\lceil R\rceil/R$ and $\tau\lceil t/\tau\rceil/t$ are between one and two. These estimates are for sufficiently small $x$ after the frequencies and $\Lambda$ are fixed. Earlier added eigenvalues are exactly the prescribed $\zeta_j$ by the determinant identity. It suffices to separate the real parts from the original spectrum at each scale. The new diagonal loss is $x(\Lambda+O(x+|\theta|))$. Its plane rotation costs at most $C_b x+O(|\theta|x)$ with $C_b$ fixed by the frequencies. As a result the latter can be made a small fraction of the diagonal loss.

For example, suppose the desired route has successive link bounds $x d_1,\ldots,x d_m$ with $0< d_i\le1$. An original entry at most $\xi x\prod_i d_i$ in absolute value can be moved onto that route, with each link at most $C\xi^{1/m} x d_i$, for small $\xi$ and bounded $m$. Split off the first link in (H2) using $|l|=\xi^{1/m}d_1$, leaving a rank-one link for the rest, and iterate. The direction at each new end has support in its assigned letter. The dimension at most triples at each operation. This argument applies to one directed entry at a time and leaves the other old entries unchanged.

### H.2. Three copies of a space of group means

Suppose three copies of a space of group means have identical letter projections and the same transition $C$. In the three-dimensional index of the copies use the mutually orthogonal vectors

$$
 q=(\sqrt\tau,1,1),\qquad
 \lambda=(1,-\sqrt\tau/2+c,-\sqrt\tau/2-c),\qquad
 \beta'=(1,-\sqrt\tau/2-c,-\sqrt\tau/2+c),\qquad c=\sqrt{1/2+\tau/4}.
 \qquad\text{(H5)}
$$

Arbitrary other coordinates may already couple to the $q$ direction. Suppose the global constant lies in those other coordinates and the projections respect the decomposition into those coordinates and the three copies. For a map $G$ from the other coordinates to one copy with $G1=0$, add directly to the step the two blocks $\lambda\otimes G$ and $`(\beta')^*\otimes G^*`$ in opposite directions. In the order $\lambda$, then the other coordinates together with $q$, then $\beta'$, the result is block upper triangular. Consequently every word between constants, even at individual internal steps, and both unit identities are unchanged. This addition is made **after** any shears.

If corresponding groups have masses $\tau\nu,\nu,\nu$ within each letter, the common parts of the basis functions $g_a$ in G.4 cancel in both new blocks, by orthogonality to $q$. At the first group the two entries in density have the same coefficient $1/\sqrt{\tau\nu}$ times the row of $G$ and its transpose, up to the fixed letter normalization. At the other two groups coefficients are bounded by $C/\sqrt\nu$. This supplies positive transitions in both directions in the first copy using smaller changes in the other two.

### H.3. The signed coordinates and their sampled words

Use the ordinary sites, the coordinates $d',U,u^-,w,f$ and the angle $a$ of G.3 with (H1). Retain $B=e^{hQ}$, the $w$ block $T_0$, and the higher harmonics of the interpolated polygon. Replace (G6) on $(U,w)$ by the symmetric block

```math
 H_0=\begin{pmatrix}
 \mathrm{diag}(1-hr_i)&-\chi h M\\  -\chi h M&T_0
 \end{pmatrix},\qquad
 Y_0=\sum_i v_i U_i f_i^*,\quad X_0=-Y_0^*,\quad
 v_i=-\frac{B_{df}\tan a}{B_{ff}-1+hr_i}.
 \qquad\text{(H6)}
```

Put $1-hr_i$ also on $u_i^-$. We use a fixed large integer $J$. Assign $j=J+1,\ldots,J+4$ bijectively to the four centres and tune $r_i\asymp r$ so that the four fast eigenvalues are $z^j$. Indeed in $(I-H_0)/h$ the prescribed values $l_j=(1-z^j)/h$ have pairwise separations at least $cr$ and are at distance at least $cr$ from the bounded slow block. Vary each $r_i$ in the interval $[l_j-1,l_j+1]$ assigned to it. The eigenvalue near it is $r_i+O(1/r)$ uniformly, by first using the bounded perturbation of the block diagonal matrix and then the Schur complement of all but that row and column. The update $r_i\mapsto l_j-(\text{eigenvalue}-r_i)$ gives a continuous self-map of the product of the four intervals for large $r$. Brouwer's fixed point theorem gives the tuning. We have $|v_i|\le C v$ and the exact cancellation in (G7) at each centre.

Use (G4) at dimensionless step $h/\tau$, terminal rate $u$, and frequency indices multiplied by $\lceil t/\tau\rceil$. The sampled powers still have exponent $jk$. The rotation angles in the proof of (G4) have order $h/\tau$, with the same bounds up to fixed factors. Write $l$ for a dimensionless rate and $L=l/\tau$ for its physical value. There are $O(1+u^\beta)$ terms, boundedly many per unit interval of $l$, with

```math
 l_0\le l\le u,\qquad
 \|Z_p-(1-hL)I\|\le\rho hL,\qquad |b_p|\le C(1+l)^{-12}.
 \qquad\text{(H7)}
```

If $P_j$ is the fast eigenprojection and $P_s=I-\sum P_j$, form at each level $p$

$$
 H'=H_0P_s\otimes I+\sum_j P_j\otimes Z_p^j .
$$

Use $Y_p$ with each $U_i$ in $Y_0$ replaced by $`\sqrt{|b_p|}\, U_i\otimes D_p`$. In $`Y_0^*`$ replace $`U_i^*`$ by $`\mathrm{sign}(b_p)\sqrt{|b_p|}\, U_i^*\otimes A_p^*`$ to give $X_p$. The second factor carries no new letter. In each sampled word its dependence is polynomial in $Z_p^k$, with the same matrix coefficients as for the substitution $Z_p=z$. Thus (G4) cancels the ordinary term of (G3). All subsequent operations of H.1 preserve the identity with the maps zero on new coordinates.

### H.4. Localizing the links at the auxiliary sites

We describe the needed sizes in detail. The distance is the number of square edges between letters. In this subsection $\xi$ denotes a positive coefficient that can be made arbitrarily small, independently of the clock parameters satisfying (H1), by choosing the fixed constants in the order given below. The notation can denote different such coefficients in successive bounds.

In a unit fast eigenvector with leading coordinate $U_i$, the other coordinates at distance $d\ge1$ are bounded by $\xi/r^d$. Other coordinates at the same letter and all other $U$ coordinates are bounded by $\xi/r^2$. To prove this, remove the leading coordinate in the eigenvalue equation of $(I-H_0)/h$. Invert the diagonal differences, of magnitude at least $cr$, and expand in the bounded off-diagonal matrix. The first link costs $\chi$. A link between distinct letters of distance $d$ costs at most $C h^{d-1}$ before the denominator, hence $C/r^d$ after it since $rh$ is small. Reaching the original letter again or reaching another $U$ needs at least two links. The terms beyond any fixed distance are bounded by a geometric series because the dimension is fixed. This proves the estimates, including the same bounds on the projection tails.

Consequently the $U_i$ diagonal block of $H'$ equals $Z_p^j+O(\xi h/r)$ and the $w,w$ block equals $T_0\otimes I+O(\xi h/r)$. In positions between distinct coordinates of the same letter outside the $U_i$ diagonal block the change from $H_0\otimes I$ is $O(\xi h/r)$. These assertions follow by multiplying the two eigenvector coordinates by $Z_p^j-z^j I=O(rh)$. At distance $d=1,2$ with $b\ge1$ endpoints of type $U$ the bound is

$$
 \xi h L^{1-d}(L/r)^b. \qquad\text{(H8)}
$$

For one $U$ and distance one use
$H'-I=(H_0-I)P_s\otimes I+\sum P_j\otimes(Z_p^j-I)$.
The slow block has norm $O(h)$, $`\|P_s U_i\|\le\xi/r`$, and the fast factors after subtracting identity are $O(h L)$. For two different $U$ endpoints the slow term uses that projection bound on both sides, and in every fast term the product of the coordinates is at most $\xi/r^2$. This gives (H8) for both distances. For one $U$ and distance two the original entry is zero and the change from $H_0\otimes I$ is at most $\xi h/r$ by the projection tails. For distance two with no $U$ the size is $O(h^2)+\xi h/r\le \xi' h/L$ with small $\xi'$ by making $rh$ small.

We now modify $H'$ by two applications of the method of H.1.

1. For each real $w$ coordinate $e$ subtract $\delta\tau h(P_se)(P_se)^*$, on the slow space, using $P_s\otimes I$ in this formula. Take $R=1$ in (H4), with a large fixed $\Lambda_0$. The dimensionless size is at most $\delta\tau^2$ and the two links are $O(\sqrt\delta h)$. Assign the added coordinates to a neighbour of the letter of $e$. Include earlier added coordinates in the slow space at each new application. Its normalized matrix remains bounded by (H2). The original $w$ diagonals are now $e^{-3h}-\delta\tau h+O(h/r+h^2)$, with an error small relative to $\delta\tau h$ by (H1). A new link to a coordinate at distance $d$ from the new letter uses a tail of $P_s e$ at distance at least $d-1$ from the old one. In particular links at distance two have the extra factor $\xi/r$, and a link to any $U$ has at least that factor even at distance one. Thus (H8) and the $d=2$ estimates persist. Off-diagonals touching $w$ within its own letter are bounded by $\xi h/r$. The leading new link goes to a different letter.
2. Use $R=l$ in (H4) on the enlarged space, with $\Lambda=2J$. Move every directed distance-two entry along a shortest route. For **each** endpoint of type $U$ insert an additional group in its own letter immediately next to the endpoint, also doing this on distance-one entries with such endpoints. Prescribe size $h$ to each ordinary route edge and $hL^2/r$ to each inserted same-letter end link. With $x=hL$ in H.1, the resulting allowed size before routing is

$$
 \frac{h^d(hL^2/r)^b}{(hL)^{d+b-1}}
 =h L^{1-d}(L/r)^b .
$$

The small coefficients in (H8) therefore give arbitrarily small coefficients on the routed links. The same argument covers $d=2,b=0$. The number of original directed entries and the number of operations for each are bounded in terms of the initial dimension alone.

Call the resulting matrix $H_p$. A slow added coordinate has scale $1/\tau$, a fast added coordinate and each $U$ have scale $L$, and each $w$ has scale $\tau$. We have proved the following bounds.

- The rows and columns of every $U$ stay in its own letter. Outside its original diagonal block, its links to a fast addition cost at most $\xi hL^2/r$, and those to $w$ or a slow addition cost at most $\xi h/r$. Here the projection tail at a slow addition of the same letter uses the distance-one bound just proved.
- Between distinct letters there are only nearest-neighbour entries. Corresponding $w$ coordinates have coefficient $h/3+O(h^2+h/r)$, and the others are at most $C\sqrt\delta h+\xi h$ in magnitude.
- Relative to $e^{-3h}$, the losses on $w$, slow additions, $U$ and fast additions are respectively comparable to $\delta \tau h,\Lambda_0 h/\tau,J hL,2J hL$. For the last three the constants can be taken between $1/2$ and $2$ of the listed values. Within a letter, the off-diagonals touching $w$ have size $\le \xi h/r$. The same bound holds between $U$ and the slow additions. Other off-diagonals within the fast class have size $\le\xi hL$ except for the plane rotations in (H4). The plane rotations can be made an arbitrarily small fraction of their diagonal losses. There are no additional same-letter links between a slow addition and a fast addition. Indeed the only same-letter links inserted in step 2 outside its new planes have an original $U$ endpoint.

For the uniform choice of dimensions, fix $\beta$ and hence the initial dimension bound in (H7) first. The counts in the two operations and the frequency list in (H4) can now be bounded independently of $J,\Lambda_0,\delta,\chi,\rho$. Choose $\Lambda_0$ large for the slow rotations and $J$ large for the fast ones. The initial slow spectrum has bounded size in units $h/\tau$. At the fast scale the slow and earlier slow-added spectra have normalized size $O((1+\Lambda_0)/l)$, while $Z_p^j$ has normalized loss close to $j$, by choosing $\rho,rh$ small. Thus the choices of $\Lambda$ in the two operations have the required separation, with $l_0$ large. Distinct frequency indices separate earlier additions at the same scale. Next take $\delta$ sufficiently small, then $\chi,\rho$ sufficiently small and positive, then increase $`l_0,U_*`$ and decrease $`b_*,h`$ as needed. All operations have uniformly bounded normalized matrices and coefficients, since their number is bounded and the hypotheses of H.1 hold at each stage.

Finally put together $X,Y$ from (H6) and all the levels. Because the $U$ rows and columns in the copies stay at the same centre and (H6) has diagonal $UU$ block, we have

$$
 XHY=\sum_i D_i f_i f_i^*,\qquad |D_i|\le C v^2rh . \qquad\text{(H9)}
$$

This uses $XY=0$, the bounds on $H_p-I$ and summability of $|b_p|$. The expression is a real diagonal on these four coordinates, even though each copy can be asymmetric.

### H.5. Weights and positive backgrounds

At each centre give each real coordinate of $H_p$ a group with two equiprobable sites supporting its unit sign. Give it two corresponding groups of one site each, carrying no sign. Inside that centre the three masses are respectively $\mu_p,\nu_p,\nu_p$, where

$$
 \nu_p=C_* \epsilon^2\eta^2 |b_p|l^2,\qquad \mu_p=\tau\nu_p .
 \qquad\text{(H10)}
$$

The number of groups per level per centre has a fixed bound $q_0$. We need not balance that number across centres. Let $\sigma_i$ be their total conditional mass at $i$, and use the group-mean basis of G.4 there with $\mu_0=1-\sigma_i$. Then
$\sum_p(1+l)^6\nu_p\le C C_* \epsilon^2\eta^2$ by (H7), and $\sigma_i\le C C_* \epsilon^2\eta^2$. Use the ordinary normalization of G.3 with this local $\sigma_i$.

For each $p$ put the same symmetric block $C$ on the group means in each of the three copies. Use zero between different copies or different levels. Write $\lambda_a=\tau,1/\tau,L$ for $w$, slow additions, and the fast class ($U$ or fast additions), respectively. In a single letter use $e^{-3h}I+hW$ with

$$
 W_{aa}=-c_2\lambda_a,\qquad W_{ab}=c_3\min(\lambda_a,\lambda_b)\quad(a\ne b)
$$

before the following symmetric additions of row sum zero. Inside the slow additions add $c_5\Lambda_0/\tau$ at each distinct pair and subtract the row sum on the diagonal. Inside the fast additions do the same with $c_5 J L$. Between adjacent centres give all pairs $c_4 h$, adding a further $h/2$ at corresponding $w$ coordinates. Use zero between opposite centres.

Choose $q_0 c_4<1/8$ and $q_0 c_5<1/16$. The dimensions precede those choices. Take $\Lambda_0,J$ large enough for the plane rotations to cost less than half the corresponding $c_5$ term. Take $\delta$ small for the $C\sqrt\delta h$ links between centres, then $0< c_2<\min(1,\delta)/16$, $0< q_0 c_3< c_2/4$. In H.4 choose $\xi$ small and $U_*$ large enough that the remaining same-letter off-diagonals fit within half the $c_3$ terms, using $1/r=\tau/u$. All noncorresponding intercentre entries then fit within half the $c_4$ term, and corresponding $w$ entries within a strict fraction of $h/2$. On the diagonal the loss in $C$ relative to $e^{-3h}$ is smaller by a fixed fraction than the corresponding sign loss.

As in G.4 compare densities per conditional destination probability. For pairs of distinct sites inside one letter subtract the common $e^{-3h}I$. In (G10) use as one block the combination of a level and a copy, since within this combination every group has the same mass. Its row sums before multiplication by $h$ satisfy $w_a\le-3 c_2\lambda_a/4$ and $|w_a|\le c_2\lambda_a$. The constant correction has magnitude at most

$$
 C h\sum_p \nu_p L\le C C_* \epsilon^2\eta^2 h/\tau=o(h\tau).
 \qquad\text{(H11)}
$$

The last bound is uniform since $\eta\le h\tau$. The exact letter-constant part has remainder $O(h^2)$, small relative to $h\tau$ by (H1). Hence between a group $a$ and an ordinary site the density is at least $c h\lambda_a$. Between different groups $a,b$ it is at least $c h(\lambda_a+\lambda_b)$. In addition, in the same block one keeps a fixed fraction of $h W_{ab}$ divided by their mass. The sign entries can subtract at most the fraction just allowed. For opposite signs within a pair the sign diagonal loss exceeds the group-mean loss, giving positive density comparable to the sign loss divided by the group mass. On the actual diagonal all losses are $O(h L)$ in probability, so the self-transition stays positive.

On adjacent centres the row sum of the cross block is at most $5h/8$ in either direction. The coefficient one of the constant transition in conditional density therefore leaves a fixed positive fraction of $h$ at every pair with an auxiliary endpoint. Indeed the common subtractions in the analogue of (G10) use at most one such row sum divided by $\sqrt{1-\sigma_i}$ at an ordinary endpoint or two divided by $1+\sqrt{1-\sigma_i}$ and $1+\sqrt{1-\sigma_j}$ at auxiliary endpoints, up to $O(h\max_i\sigma_i)$. The additional direct block divided by the common mass strictly covers the sign entries. Opposite centres receive the constant density of order $h^2$. At leaves of the same or a different parent the letter-constant density at an auxiliary endpoint has order $h^{d+1}$ for parent distance $d$, by the strict positivity of the averaged leaf rate. All these comparisons hold in reverse as well.

### H.6. The shears and the actual probabilities

At each level apply H.2 with $\phi_i$ as in G.5 and the row of $G$ given by $`c_6 h\sqrt{\nu_p}\,\phi_i^*`$ at each fast group at $i$, zero at the other groups. Here $c_6$ is fixed and small. This uses the three copies of the group means after the sign shears (E5). The sign coordinates and the ordinary space are among the other coordinates in H.2. Since each $\phi_i$ is a combination of letter constants, $\phi_i^*1=0$ and there is no action on the group means through $\phi_i$. For either direction, a first-copy fast group gains a density at least $c c_6 h/\sqrt\tau$ at every one of its parent's leaves. The negative part in that same centre is of size $O(c_6 h/\sqrt\tau)$, covered by the $hL$ background. In the other two copies both changes are $O(c_6h)$. The cancellation of common parts in H.2 leaves ordinary pairs untouched.

We verify that the terms from (E5) fit these probabilities. The sitewise magnitude of $X_p,Y_p$ on the first-copy $U$ pairs is at most

```math
 \frac{C v\sqrt{|b_p|}}{\sqrt{\mu_p}}
 \le \frac{C\sqrt\tau}{\sqrt{C_*}\,l}. \qquad\text{(H12)}
```

They vanish on all other auxiliary groups. The linear changes use $B-I$ and $H_p-I$. By (G5), $B-I$ here uses only the local centre and its leaves, with magnitude $O(h)$. Its centre component is supported on ordinary sites. The $U$ rows and columns of $H_p-I$ stay in the local letter. On the fast class their size is $O(hL)$, so the change to leaves is at most $`C h/\sqrt{C_*\tau}`$. For $`w`$ and slow additions the relevant entries are $`O(\xi h/r)`$ and carry the same factor (H12), since these sites at the level have the same pair mass. This gives a small multiple of $`h`$ at their own leaves. Thus with $`C_*`$ large after $c_6$ the gain and the backgrounds suffice. The cubic term $-YXHY$ has an extra factor $O(v^2rh)$ on (H12) by (H9) and is covered at the same leaves.

For clarity, the quadratic term $Y(XH-BX)$ need not vanish across centres. In it $Y$ selects the $f_i$ row. If the right coordinate is auxiliary, that row of $XH-BX$ is local at $i$ and the bounds are those for $H_p-I$ just obtained together with $O(h)$ times (H12). The left endpoint has amplitude bounded by (H12) or by $Cv$ on ordinary sites. With two fast endpoints the change is at most $`C h/C_*`$, with $`w`$ or a slow addition on the right and a fast left endpoint it is even smaller. If the left endpoint is ordinary and the right is $`w`$ or a slow addition, the bound is
$`C v h\sqrt\tau/(\sqrt{C_*}l)`$, small compared with $h\tau$. With the ordinary endpoint on the right, the local $U_i$ coefficient before multiplying by $Y$ is $O(vrh)$. There is also a coefficient of size $\chi h|v_i|$ at **the neighbouring** $w_{M(i)}$ from $X_0 H_0$ in (H6). It contributes at most $C\chi h v\sqrt\tau/(\sqrt{C_*}l)$ with a first-copy left endpoint, covered by the adjacent-centre background. With two ordinary endpoints it costs $O(\chi h v^2)$. These estimates include cases with different levels since no bound uses equality of their rates.

For two ordinary endpoints use the positive paths in G.6. Relative to that baseline, (H6) has no $UU$ movement between centres. Reducing the diagonal on $u,u^-$ together again gives mixing of the two signs within each type, without a term between types two and three. The local error from rotating $d,u$ is $O(arh)=O(\epsilon h^2)$. The $Uw$ term occurs only on the paired edges. On two type-one endpoints there it adds exactly $`\sqrt2\chi h\sin a\,(w(x)+w(y))`$ before restoring the ordinary normalization. This pays for the interpolation error under (G15), by the sign argument for (G14). With another type present the $O(\chi h)$ term fits the positive direct edge. On all other edges the path bounds in G.6 suffice.

At a local leaf the $`u f_i^*`$ coefficient and its transpose cancel by (H6), leaving a change $`O(ha^2)`$ in the $`d f_i^*`$ coefficient and a cubic term $O(v^3rh)$. At the neighbouring parent's leaves the $Uw$ link costs $O(\chi h v)$ and there is no further nonlocal leaf change. Between leaves (H9) costs $O(v^2rh)$ within one parent. The local centre terms outside the rotated plane cost $O(hv+v^2rh)$, and the off-centre quadratic term just computed is $O(hv^2)$. They fit respectively the $h^3,h^2,h^2,h^2,h^3$ margins of G.6 since $a=\epsilon h/r$ and $v=\epsilon h/r^2$.

As in G.6 rescale the nonnegative polygon products together with their constant terms, keeping the common identity within each centre intact. The group-mean change between ordinary sites is bounded by (H11) at the same centre and $C h\max_i\sigma_i$ on adjacent centres. The additional changes to the constant terms between centres at distance $d>0$ and at their leaves are bounded by $C h^d\max_i\sigma_i$ and $C h^{d+1}\max_i\sigma_i$, respectively. The latter bound includes $d=0$ for the local leaf. Since $\eta\le h\tau$, (H11) is at most $`C C_*\epsilon^2 h^3\tau`$ and the adjacent-centre and local-leaf changes are at most $`C C_*\epsilon^2h^3`$. Take $\epsilon$ sufficiently small after $C_*$. This preserves fixed positive fractions of all margins, uniformly in polygon size. The diagonal probabilities on ordinary sites keep their no-jump contribution up to a small loss $O(rh+h)$.

### H.7. Paying for each internal step

On pairs involving a first-copy site the forward and reverse densities lie between fixed positive multiples of the same quantity. The common quantity consists of the backgrounds just described, the large symmetric group-mean entries where present, the diagonal-loss difference on opposite signs, and the two-way leaf gain on fast sites. All signed changes fit strict fractions of these bounds. Every first-copy site leaves itself with probability at most $C h L$, including the addition in H.2. Thus the contribution of these pairs to one-step entropy production is bounded by

$$
 C h\sum_p\mu_p L\le C C_* \epsilon^2 h\eta^2 .
$$

For the second and third copies the large same-letter entries of $C$ are symmetric in stationary density. Away from the first copy the only directional differences involving these groups come from H.2. Their densities differ by at most $C c_6 h$ and have bounded forward-to-reverse ratios in either direction. Integrating the absolute difference and using the bounded log ratio costs at most $C h\sum_p\nu_p\le C C_*\epsilon^2h\eta^2$. Charging the full exit probabilities of these two copies would have lost a factor $1/\tau$.

For ordinary pairs, the baseline, the linear shears with $X_0=-Y_0^*$, the group means and (H9) are symmetric. The local quadratic term acts diagonally on the $U_i$ coordinates. The off-centre quadratic difference is $O(hv^2)$, and the local cubic difference at leaves is $O(v^3rh)$. Applying the squared difference bound of G.7 with the $h^3$ margins gives total cost at most
$C(v^4/h+v^6r^2/h)\le C h v^2$.
Thus the step is stochastic, stationary by (G3) and H.2, and has entropy production at most $h\eta^2$ for sufficiently small $\epsilon$. The same arguments give exact agreement of all required samples.

Finally choose $n$ a sufficiently large fixed integer multiple of $N_1$ for (G15). There are $O(n+1+u^\beta)$ states, with $u\le C/h$. The mass of all polygons is $\gamma\sum_i (1-\sigma_i)/24=1/24+O(\sqrt h+\epsilon^2\eta^2)$ with constants allowed to depend on the fixed choices. The entropy of the added groups is $O(\eta^2(1+|\log\eta|))$ by (H7), (H10) and $\tau|\log\tau|\le1$. The other ordinary states have bounded count. The argument of G.8 now gives the entropy and state upper bounds, including $N_1\ge c h^{-1/(w+2)}$ in (H1) under the power condition. Proposition J gives the lower bounds. $\square$

### H.8. A rational check of the two operations

For (H2) take one old coordinate, $A=-1$, $x=1/4$, $k=4$, $\theta=1/4$ and $u=v=1$. Choose $\zeta=-4\pm2\mathrm i$ so that $1+x\zeta=\pm\mathrm i/2$. Write $q(w)=w^2+q_1 w+q_0$ with $q_1=8-\theta$ and $q_0=20-\theta$. The same rational function $1-(w+1)^2/q(w)$ is realized with

```math
 D=\begin{pmatrix}0&-q_0\\1&-q_1\end{pmatrix},\quad
 a=(1,0)^{\mathsf T},\qquad b^*=(q_1-2,q_0-1-q_1(q_1-2)).
```

This companion form avoids rounding the roots. Take $l=1/2$ in (H2) and give the two new coordinates one shared letter different from the old letter. The two maps are $F=(1,1/2,-27/8)$ and $G=(1,27/104,1/26)^{\mathsf T}$. The routine **letter_route** checks both intertwining identities, both compressed projections and every entry of (H3). The first entry changes from $3/4$ to $11/16$ and the first entry of the fourth power is still $81/256$. This is a signed matrix illustrating the word identity only. For (H5) take $\tau=1/4$ so that $\sqrt{\tau}=1/2$ and $c=3/4$. The same routine checks all three orthogonality identities giving the common-part cancellation and the factor two at the first group.

[Continue to Appendix I](PROOF-6.md)
