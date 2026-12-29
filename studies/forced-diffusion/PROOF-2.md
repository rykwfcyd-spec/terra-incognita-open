# Appendices A–C

[Sections 1–13](PROOF.md) · **Appendices A–C**

## Appendix A. How little dissipation suffices for exact agreement?

The following sharpens the role of equilibrium in the theorem. For each sufficiently large even $n$ there is an irreducible finite chain with reciprocal edges and the **exact** color law at all times, with

$$
 \#\text{states}=16n^2+24n+6,\qquad
 0<\sigma_n=O(n^{-2}),\qquad
 \text{stationary mean jump rate}=\Theta(n^2).
$$

Here $\sigma_n$ is the entropy production rate of Section 11. Thus even an arbitrarily small positive allowance for this rate admits a finite jump realization if there is no common bound on its size or activity. The infimum is zero and is never attained. The same follows for exact matching at all multiples of any fixed $h>0$, and even for its 91-time block, since either includes the equilibrium obstruction of Section 1. The estimates give one sequence.

We use the finite construction of Sections 8–11 only at the ends of a row of angular grids. On the other grids, two layers reproduce the two decay rates exactly. The index of the grid changes by one on the twisted edge. Returns from leaves put little mass at either end. This keeps the stationary flux through the exceptional states small.

### A.1. Coordinates on the grids

Use the angular origin of Section 2, with the twist on $0\to1$. Put

$$
 \Delta=2\pi/n,\quad \epsilon=2\sin(\Delta/2),\quad
 \delta=\epsilon^2,\quad f=1-\epsilon,\quad r=3-\epsilon .
$$

On grid $k$, $0\le k<n$, let $\phi=k\alpha+l\Delta$ with $0\le l<n$. Use both layers

$$
   z^{(1)}(\phi)=(f e^{\mathrm i\phi}, f e^{2\mathrm i\phi}),\qquad
   z^{(2)}(\phi)=(0,-r e^{2\mathrm i\phi}).
$$

Distinct indices label distinct states even when the coordinates coincide. Write $\widetilde b_j(z)$ for the affine leaf functions of Section 9.3, reserving $B_i$ for the matrices of Section 8.1. On layer 1 they equal $f b_j(\phi)+\epsilon\bar b_j$. On layer 2 they are $1$, $3/2-(r/2)\cos(2\phi)$ and $7/2+(r/2)\cos(2\phi)$. All are at least $\epsilon/2$.

Let $K_\epsilon$ be the convex hull of both curves with **continuous** $\phi$. Uniformly for $0\le\epsilon\le1/2$ it lies in a fixed ball and contains a ball about zero of fixed positive radius. Indeed the first curve has full affine span by Fourier independence and average zero. No nonzero linear functional can have its maximum equal to that average. The same argument with the positive-almost-everywhere densities $b_j/\bar b_j$ shows that the three return moments $y_j$ of Section 9.3 are interior to the first curve's convex hull at $\epsilon=0$. They stay a fixed distance inside for all sufficiently small $\epsilon$.

The convex hull of the $2n$ points on any grid lies within Hausdorff distance $O(n^{-2})$ of $K_\epsilon$, by linear interpolation of curves with uniformly bounded second derivatives. Consequently, any mean at distance at least $c\epsilon$ from the boundary inside $K_\epsilon$ can be realized on **any** destination grid with probability at least $c'/n^2$ on each point, for fixed $c>0$ and all large $n$. Indeed reserve a small fixed multiple of $\epsilon$ of the mass for the uniform distribution on the $2n$ points, which has mean zero. Rescaling the desired mean by the reciprocal of the remaining mass uses less than half the clearance. The point is then in the grid hull since the two support functions on unit normals differ by $O(n^{-2})=o(\epsilon)$.

### A.2. The two layers away from the ends

For the moment consider a center with no flag. Before multiplying by $a_i$, switch from layer 1 to layer 2 at rate $q$ and back at rate 1, where

$$
              q=\frac{\delta}{r/f-3+\delta},\qquad
              \eta=\frac{q}{1+q}.
$$

Both $q$ and $\eta$ are $\Theta(\epsilon)$ since $r-3f=2\epsilon$. At each switch keep $\phi$ or add $\pi$ with equal probabilities. This is possible because $n$ is even. Within the layers jump by $\pm\Delta$, with rate in **each** direction given respectively by

$$
             \frac{1-q}{\delta},\qquad
             \frac{3-f/r}{\delta(4-\delta)} .
$$

On this grid the probability $\nu_k$ uniform in $l$ with layer weights $1-\eta,\eta$ balances all these moves. The first harmonic decays at rate $(1-q)+q=1$ on layer 1 and has zero mean on leaving layer 2, where it vanishes. Since $2(1-\cos(2\Delta))=\delta(4-\delta)$, the second harmonic has decay rates

$$
   (4-\delta)(1-q)+q(1+r/f)=4,\qquad (3-f/r)+(1+f/r)=4.
$$

Thus the two coordinate functions have exactly the required action $D=\operatorname{diag}(-1,-4)$. Multiplying these internal rates by $a_i$ and adding $-d_i I$ gives the same-center block in the unnormalized matrix $G$ on an unflagged grid.

### A.3. Where to use flags

Use the red and blue pairs $(L,H)$ of Section 8.1. Every center and its waiting copy carry all $n$ grids. Give the following center grids and their copies the two flag values of Section 8.1.

- At red $L$ use $k=n-1$, and at blue $L$ use $k=0$.
- At each $H$ use both $k=0$ and $k=n-1$.

At other points put $u=0$, $x=1$. This gives $8\cdot n\cdot 2n$ points before flags, $2\cdot6\cdot 2n$ additional points from flags and six singletons. Evaluate $J_0$ on the new coordinates. Use $N,M,N',M'$ exactly as in Section 8.2 on flagged grids and set them to zero everywhere else, including at unflagged $L$. They remain independent modulo $J_0 V$ by the two flag values at each flagged $H$ and Fourier independence on layer 1. For $n>4$ the frequencies $0,\pm1,\pm2$ are distinct modulo $n$.

For this family replace the constants of Section 8.1 as follows. Keep $\beta=1/4$. Fix $\gamma$ so large that $0<a_i/(\gamma-d_i)<1/4$ at every center and the normalizer in Section 11 lies between $1/2$ and $2$ for all allowed flags. Take a sufficiently small fixed $m>0$, $x_{\min}=m/2$, then $\tau=c_0\epsilon$ with a sufficiently small fixed $c_0>0$. All two-point means in Section 9 are interior with probabilities bounded below independently of $n$. Indeed as $\tau\to0$ the prescribed low-center means tend to 1 or $m$, and the high-center means tend to 0 or $c_+x(1-m)$ with $c_+\le1/16$, $x\le 4$. The waiting rule at $H$ is unchanged.

### A.4. Means needed at flagged points

Two estimates ensure the strict interior conditions used in A.1. Use $\mathbb B$ for the unit ball in $\mathbb C^2$ with its real Euclidean norm.

First, for $0<t<1/4$,

$$
          (I+tD)K_\epsilon\subseteq (1-2\epsilon t/r)K_\epsilon .
$$

For a linear functional $\operatorname{Re}(U z_1+V z_2)$ write $h$ for its maximum on $K_\epsilon$. Then $h\ge r|V|$ by layer 2. On layer 1 the transformed maximum is at most $(1-t)h+3tf|V|$, and on layer 2 it is at most $(1-4t)h$. Use $r-3f=2\epsilon$. Since $K_\epsilon$ contains a fixed ball at zero, the means $B_i z$ in Section 9.1 have clearance at least $c\epsilon$. For (7) the two conditional means from (8) differ from $B_i z$ by $O(\tau)$ uniformly, so a sufficiently small $c_0$ retains this clearance up to a constant factor. The same perturbation of the leaf means $y_j$ leaves a fixed positive clearance.

Second, for either choice of $S$ and $0<t\le1/2$ there is $b>0$ independent of $t,\epsilon$ such that

$$
       [I+t(S^{-1}-I)]K_\epsilon + bt\mathbb B\ \subseteq\ K_\epsilon .
$$

It suffices by convexity to prove a uniform strict inclusion at $t=1/2$. Otherwise compactness over unit normals, the curves and $0\le\epsilon\le1/2$ would give a common supporting plane for a curve point and its rotation by $S^{-1}$. On layer 2 this is impossible since $h>0$ and $2\alpha$ is nonzero modulo a turn. On layer 1 the nonnegative trigonometric polynomial

$$
          h/f-\operatorname{Re}(U e^{\mathrm i x}+V e^{2\mathrm i x})
$$

would vanish at two points $x_1,x_2$ separated by $\alpha$ up to sign. It must be a positive multiple of $(1-\cos(x-x_1))(1-\cos(x-x_2))$. Indeed multiplying each expression by $e^{2\mathrm i x}$ gives a polynomial in $e^{\mathrm i x}$ of degree at most four with the same two double roots. Comparing constant and second-harmonic amplitudes gives $V\ne0$ and $(h/f)/|V|=2+\cos\alpha<3$, contrary to $h\ge r|V|$ and $r/f\ge3$.

For the two multipliers $C_2,C_{\min}$ of Section 10 put $A=S^{-1}-I$, $B=S-I$ and $R=I+\tau B$. We have $S^{-1}T_S=I+\tau A$ and $R S^{-1}U_S=mI+\tau A$ by (9). Clearing denominators gives the exact identities

$$
 \begin{aligned}
 (m-x_{\min})R(S^{-1}C_2-I)&=\tau\big[(1-x_{\min})A-mB-x_{\min}\tau BA\big],\\
 (2-m)R(S^{-1}C_{\min}-I)&=\tau\big[A+mB+2\tau BA\big].
 \end{aligned}
$$

For $\tau\le1/4$ we have $\|R^{-1}\|\le2$ and $\|R^{-1}-I\|\le4\tau$ since $\|B\|\le2$. With $m$ fixed, each $S^{-1}C_j$ thus has the form $I+\tau(u_j A+v_j B)+O_m(\tau^2)$ uniformly in $\epsilon$. Both $u_j$ are positive, and the ratios $|v_j|/u_j$ are $m/(1-x_{\min})$ and $m$, respectively.

Recall that $x_{\min}=m/2$. Fix $m$ so small that both ratios times $\sup_{z\in K_\epsilon}|Bz|$ are at most $b/2$ uniformly in $\epsilon$ and the choice of $S$. Set $t=\tau u_j$. For large $n$ we have $t\le1/2$, so $I+tA$ gives clearance $bt$ by the second inclusion. The $B$ term uses at most $bt/2$ and the remaining error at most $bt/4$ for large $n$. Since $S K_\epsilon=K_\epsilon$ and $\tau=c_0\epsilon$, both conditional means have clearance at least a fixed positive multiple of $\epsilon$. Thus A.1 applies to every required angular redistribution.

### A.5. Joining the grids

The following rules complete $G$. All references to preserving the angular indices mean preserving both $l$ and the layer. New means are chosen on the stated destination grid as in A.1.

- Within a flagged center grid use Section 9.1, keeping $k$ fixed. Within an unflagged one use A.2. Use the waiting rules of Section 9.3, preserving the grid and angular indices. At unflagged points there is no flag to change.
- Across the square keep the weights $a_i x$ to $L_+$ and $a_i$ to $H_+$. On the $L$ to $L_+$ edge increment $k$ by one from red and decrement it by one from blue, modulo $n$. Between $n-1$ on red and 0 on blue use (9) in both directions. Otherwise both ends are unflagged and the angular indices are preserved. The change in $k$ then realizes the rotation exactly.
- All other square edges preserve $k$ and the angular indices. From a flagged $L$ to $H_+$ use Section 9.2. From $H$, if the destination $L_+$ at this $k$ is flagged, both destination centers are flagged and we use both rules from $H$ in Section 9.2. In the remaining cases choose the destination flag with mean zero whenever present.
- Use the original leaf and leaf-copy diagonals and the original edges between each leaf and its copy. From center 0 use the weights $a_0 \widetilde b_j(z)/6$. From leaf $j$ use total weight $a_{3+j}$ and first choose the grid with probabilities

  $$
       w_k=\min(k+1,n-k),\qquad p_k=w_k^2\Big/\sum_{l=0}^{n-1}w_l^2 .
  $$

  Here $p_k$ denotes grid weights only. On a flagged destination grid use the return rule of Section 9.3. On an unflagged one use A.6 below.

To check the cancellations of Section 9.2, a flagged $L$ reaches two flagged centers, even though their grid indices differ. An unflagged $L$ goes to an unflagged $L_+$ and any destination flag at $H_+$ has mean zero. In a row at $H$, either the two cancellations of Section 9.2 apply or there is only a possible mean-zero flag at $H_+$. Thus in every case the opposite $N,M$ contribute zero. The excess on the indicator and modes of $L_+$ is exactly the source $N,M$, vanishing at unflagged points. The same-center and waiting calculations of (10) hold on flagged points, and both sides vanish on unflagged points for these functions.

### A.6. Correcting the return from a leaf

On an unflagged destination grid $k$ use a density $\widetilde b'_j/\bar b_j$ with respect to $\nu_k$. We require the same mass and both complex moments as in Section 9.3, together with $\widetilde b'_j/\widetilde b_j=1+O(\epsilon)$ uniformly.

Write $v(z)=(1,\operatorname{Re}z_1,\operatorname{Im}z_1,\operatorname{Re}z_2,\operatorname{Im}z_2)^\top$, $z_\star(x)=(e^{\mathrm i x},e^{2\mathrm i x})$ and

$$
   e_{j,k}=\int b_j(x)v(z_\star(x))\,\rho(dx)
                      -\int \widetilde b_j(z)v(z)\,d\nu_k .
$$

The error vector is explicit. Write $b_j(x)=\bar b_j+c_{j1}\cos x+c_{j2}\cos(2x)$. Put $A_\epsilon=1-(1-\eta)f^2$ and $B_\epsilon=A_\epsilon-\eta r^2$. Then

$$
      e_{j,k}=\tfrac12(0,c_{j1}A_\epsilon,0,c_{j2}B_\epsilon,0)^\top.
$$

The uniform shifted grids integrate all harmonics through order four exactly. A cosine of frequency one or two has mean square $1/2$ and is orthogonal to the other four basis functions. Its amplitude enters twice, once in the rate and once in the coordinate. The amplitudes are $(f,f)$ and $(0,-r)$ on the two layers. This proves the formula, including independence of $k$. Both errors are $O(\epsilon)$ since $1-f=\epsilon$ and $\eta=O(\epsilon)$. Also $\sum_j e_{j,k}=0$ because the three rates have constant sum.

Put $\chi(\phi)=b_1(\phi)b_2(\phi)b_3(\phi)$ on layer 1 and zero on layer 2. Use

$$
      M_k=\int\chi vv^\top\,d\nu_k,\qquad
      \widetilde b'_j=\widetilde b_j+\chi v^\top M_k^{-1}e_{j,k} .
$$

Let $M_\circ$ be the uniform circle integral of $\chi vv^\top$ at $z_\star$. With $D_f=\operatorname{diag}(1,f,f,f,f)$ the exact factorization for $n>9$ is

$$
 M_k=(1-\eta)D_f M_\circ D_f,\qquad
 \det M_k=(1-\eta)^5 f^8\det M_\circ.
$$

Indeed $\chi$ vanishes on layer 2 and the integrands on layer 1 have degree at most nine. Summing the roots of unity gives their circle integrals for every grid shift. The matrix $M_\circ$ is positive definite since a nonzero linear combination of the five trigonometric functions cannot vanish on an open arc where $\chi>0$. The calculation in Section 13 gives $\det M_\circ=28209375/67108864$ from constant Fourier coefficients. Hence the inverse norms stay bounded uniformly. Since $\chi\le C b_j(\phi)$ on layer 1 and $\widetilde b_j\ge f b_j(\phi)$ there, the desired relative error follows even close to zeros of a leaf rate. The correction integrates against $v$ to $e_{j,k}$, supplying the exact mass and moments with positive density.

This completes (6) and (10). All positive edges have positive reverses. For a square edge preserving angular indices, both directions allow every available destination flag. For the edge joining the ends every pair of angular indices has positive weight in both directions. The other support checks follow from positivity of both leaf directions, the symmetric supports in A.2, the flag rules and the full support in A.1. Every point can reach a leaf and a leaf can reach every point in center 0, from which the square and copies are accessible. The normalized generator of Section 11 is therefore finite and irreducible. The same proof using the normalizer $H$, the row $\ell$ and the projection $\Pi$ gives exact agreement at all times. In A.7 and A.8 the symbol $H$ always denotes the normalizer.

### A.7. Stationary mass near the ends

Write $\widehat Q$ for the normalized generator and $\widehat\pi$ for its true stationary distribution. Let $P_k$ be the total stationary mass on grid $k$ at all centers and their copies. We need the bound

$$
                              P_k\le C p_k .
$$

There is no assumption that $p_k$ is stationary. Consider the time between entering center 0 from a leaf and next reaching any leaf. Ignore internal moves when counting changes of location. The rate of a location change is bounded above and below by fixed positive constants, as are the rates of the prescribed square and waiting moves and the total rate from center 0 to the leaves. Indeed $x$ and the ratios of $H$ are bounded above and away from zero and $\sum_j \widetilde b_j=6$. These bounds hold in every state even as internal motion speeds up. In detail, take a lower bound $c>0$ on the rate of a prescribed next location along a route to a leaf, with the last step allowed to reach any leaf, and an upper bound $C$ on total location-change rate. The probability of no location change up to time $s$ lies between $e^{-Cs}$ and $e^{-cs}$ by integrating the conditional rate. Hence the expected waiting time is at most $1/c$ and the probability that the desired move occurs next is at least $\int_0^\infty c e^{-Cs}\,ds=c/C$. There is a route of at most four changes from every starting location, including any initial return from a waiting copy. Thus the number of changes before a leaf has a uniform geometric tail.

Each change shifts the grid by at most one in cyclic distance. Starting in grid $l$, the expected occupation time of grid $k$ before hitting a leaf is therefore bounded by $C\theta^{\operatorname{dist}(k,l)}$ for some $0<\theta<1$, by summing the tail from that distance onwards. The stationary rate of entries from leaves to grid $l$ is at most $C p_l$ by the return rule and the bounds on $H$. Multiplying entry fluxes by these occupation times gives the stationary masses. Indeed on the set of centers and their copies the restricted stationary row solves $\widehat\pi_{\rm res}\widehat Q_{\rm res}=-j$ with $j$ the row of entry fluxes, so $\widehat\pi_{\rm res}=j\int_0^\infty e^{t\widehat Q_{\rm res}}\,dt$. The integral is finite by the uniform mean hitting-time bound. Since $w_l\le w_k+\operatorname{dist}(k,l)$ and $w_k\ge1$, summing the geometric bound gives $P_k\le C p_k$. In particular the flagged states have total mass $O(n^{-3})$.

### A.8. Entropy production

On each unordered edge choose an orientation and let $F_{xy}=\widehat\pi_x\widehat Q_{xy}$. For any strictly positive reference weights $\xi$ put

$$
      A_{xy}=\log\frac{\xi_x\widehat Q_{xy}}{\xi_y\widehat Q_{yx}} .
$$

Stationarity cancels the differences of $\log(\widehat\pi/\xi)$ in the entropy sum. Hence

$$
 \sigma_n=\sum_{\{x,y\}}(F_{xy}-F_{yx})A_{xy}
   \ \le\ \tfrac12\sum_{\{x,y\}}(F_{xy}+F_{yx})A_{xy}^2 .
$$

Indeed $(u-v)\log(u/v)\ge2(u-v)^2/(u+v)$ for $u,v>0$, since $\log t-2(t-1)/(t+1)$ vanishes at 1 and has derivative $(t-1)^2/[t(t+1)^2]\ge0$. Apply Cauchy–Schwarz with weights $F_{xy}+F_{yx}$ and divide out $\sqrt{\sigma_n}$ if positive.

For the reference weights $\xi$ take the location masses $\pi$ of Section 2, multiplied at centers and their copies by $p_k$, by the point mass under $\nu_k$, and where applicable by the probability of the flag under its mean-zero distribution.

- On edges with no flagged endpoint, $H=1$ at both ends. Internal moves and waiting edges have $A_{xy}=0$. On leaf edges the reference flow ratio reduces to $\widetilde b_j/\widetilde b'_j$ or its reciprocal, so $|A_{xy}|=O(\epsilon)$ and the total flow is bounded.
- On square edges with no flagged endpoint, $A_{xy}=0$ if $k$ is unchanged. Otherwise $|A_{xy}|=|\log(p_k/p_l)|\le C/w_k$ for neighboring grids. The stationary flux out of grid $k$ on square edges is at most $C P_k$. Using the same bound for either orientation gives a contribution at most $C\sum_k p_k/w_k^2=O(n^{-2})$, since $\sum_k w_k^2=\Theta(n^3)$.
- On edges touching a flagged state, $|A_{xy}|=O(\log n)$. All reference weights and positive rates are bounded below by inverse powers of $n$ by A.1–A.6, and rates are $O(n^2)$. The total flux here is $O(n^{-3})$. Flagged points have bounded exit rates, and stationarity equates total entrance and exit flux across their boundary. This gives $O(n^{-3}\log^2 n)$.

It follows that $\sigma_n=O(n^{-2})$. It is strictly positive by the impossibility of finite equilibrium in Section 7. Finally, the main centers together retain mass bounded away from zero since $\ell J_0$ is the reference stationary functional and $1/2\le H\le 2$. The flagged mass vanishes. At each remaining main center both layers have jump rates of order $n^2$, and no rate of leaving any state exceeds a constant times $n^2$. This proves the mean activity assertion.

## Appendix B. Why reciprocal finite chains need at least 56 states

The rank 46 counts observable directions. How many states must implement them? Suppose a finite continuous-time chain has reciprocal edges and agrees with $Y$ for **all** finite sets of observation times. We prove that the number $N$ of states of positive stationary mass satisfies $N\ge56$. We allow reducible chains, repeated eigenvalues, generalized eigenvectors and functions invisible in the color probabilities. This argument uses arbitrarily short and long gaps. It gives no such bound for agreement on the 91-time block alone.

The proof finds four spaces, one for each waiting circle. Each must have room for at least six directions even though only five are visible there. The reason is that a sequence of four moves can leave a trace of rotation in just one direction. A further dimension is needed because projections onto all four circles cannot be implemented simultaneously by positive matrices.

### B.1. What transfers to the reference

Use hats for the finite chain and discard states of zero mass. Write $\mu$ for its positive stationary row. By Section 8 the map $\Phi:W^+\to V$ sending future word vectors to their reference counterparts is onto, even when its kernel is nonzero. It preserves 1 and intertwines the color projections and the semigroups. This follows on each word by specifying the starting color or prepending an interval and summing over its starting color. Differentiation at zero then gives the generators.

Say that a matrix $\widehat D$ **induces** $D$ if it preserves $W^+$ and $\Phi\widehat D=D\Phi$ there. This property persists under linear combinations, products and simultaneous limits, since the spaces have finite dimension. We will use two consequences.

- The characteristic polynomial of $D$ divides that of $\widehat D$. Take a basis adapted to $\ker\Phi\subset W^+$ to see the quotient as a diagonal block. The same argument works for an invariant subspace of $W^+$ mapped onto a chosen subspace of $V$.
- The stationary total is $\mu\widehat D1=\langle1,D1\rangle_\pi$, since the two stationary functionals already agree on words. For nonnegative $\widehat D$, each entry in row $x$ is at most this total divided by $\mu(x)$. Thus a bounded sequence of totals gives a convergent subsequence of matrices. If the reference matrices converge, every subsequential limit induces the intended limit. In particular, a nonnegative matrix is power bounded if its reference counterpart has bounded stationary totals for all powers.

Here are the finite matrix facts used below. A nonnegative irreducible matrix with positive diagonal has a strictly positive power, by padding paths with loops. Its powers divided by the corresponding powers of the spectral radius converge to a rank-one projection with strictly positive entries. To recall the proof, for a strictly positive matrix $B$ of spectral radius $r>0$ take

$$
              u_s=\sum_{k\ge0}s^{-k}B^k1,\qquad s>r .
$$

Its sum of coordinates diverges as $s\downarrow r$ since $\|B^k1\|_\infty=\|B^k\|_\infty\ge r^k$ for the maximum row-sum norm. Normalize by the coordinate sum and pass to a limit. The identity $Bu_s=s(u_s-1)$ gives an eigenvector at $r$, strictly positive by positivity of $B$. Diagonal similarity using this vector makes $B/r$ stochastic. A maximal-modulus coordinate of an eigenvector on the unit circle forces all coordinates equal by equality in the triangle inequality. Bounded powers rule out a nontrivial Jordan block there. The same argument on the transpose supplies the strictly positive left vector. This proves the limit by Jordan form. For a matrix with a strictly positive power, that power's positive eigenline is preserved by the original matrix, which acts there by a positive scalar. The same limit follows for every residue class of the exponent.

For an irreducible same-color block $L_D$ of $\widehat L$, every $e^{tL_D}$ is strictly positive for $t>0$ by shifting the diagonal before expanding. Applying the preceding fact at $t=1$ shows that $L_D$ acts on the positive eigenline by a real number $-c_D$, with all other eigenvalues of strictly smaller real part. Hence $e^{c_Dt}e^{tL_D}$ converges to the positive rank-one projection. Reciprocity separates the blocks, with no one-way links between them. Since

$$
                     \mu e^{t\widehat L}1
                      =\langle1,e^{tL}1\rangle_\pi\le e^{-t},
$$

each $c_D\ge1$. Consequently $\widehat P=\lim_{t\to\infty}e^{t(\widehat L+I)}$ exists and induces $P$. It is the positive projection on each block with $c_D=1$ and zero elsewhere.

### B.2. Two measurements of a return

Using $M_t$ from Section 3 put

$$
         \mathcal A=M_0=PF^2P,\qquad T=PF^3P .
$$

On the copy $j'$ the reference multipliers of $\mathcal A$ and $M_t$ at mode $k$ are

$$
                \lambda_j,\qquad \lambda_j e^{-(d_j+a_jk^2)t}.
$$

For a leaf only $k=0$ occurs. Both operators vanish on main locations. The order of factors in $\mathcal A$ differs from that in $A=FPF$ of Section 3.

For $t>0$ the support of $\widehat M_t$ is independent of $t$ and symmetric. The factors have symmetric supports and reversing their order gives the same list. The support of $\widehat{\mathcal A}$ is symmetric and contained in it. Every active row of $\widehat M_t$ already has a positive diagonal entry in $\widehat{\mathcal A}$, since a path through the first two factors $\widehat P\widehat F$ can be reversed. Omit inactive rows and columns. For a connected component $C$ of the support of $\widehat M_t$ let

- $b_C>0$ be the spectral radius of $\widehat{\mathcal A}|_C$,
- $c_C$ be the smallest $c_D$ among the same-color blocks contributing through $e^{t\widehat L}$ to $\widehat M_t|_C$.

On $C$ both $b_C^{-n}\widehat{\mathcal A}^n$ and $e^{c_C t}\widehat M_t$ have nonzero nonnegative limits. For the first limit split the support of $\widehat{\mathcal A}|_C$ further if necessary and apply B.1 on each piece. For the second use the positive limiting projections on contributing blocks with minimal decay rate, between nonnegative outer factors.

**Claim.** For every $C$ some $j\in\{0,\ldots,6\}$ satisfies both $b_C\le\lambda_j$ and $c_C\ge d_j$.

Use the partial order $(b,c)\preceq(b',c')$ if $b\le b'$ and $c\ge c'$. Choose any maximal pair $(b,c)$ among $(b_C,c_C)$. Fix an integer $r$ large enough that $\widehat M_1^r$ is strictly positive within every $C$. For integers $n\ge1$ and $t>0$, B.1 gives

$$
  \mu\widehat{\mathcal A}^n\widehat M_1^r\widehat M_t1
     =\sum_{j=0}^6\pi_{j'}\lambda_j^{\,n+r+1}e^{-rd_j}e^{-td_j}.
$$

For sufficiently large $n$ the left side is a finite sum of terms $z^ne^{wt}$ times polynomials in $n,t$, by Jordan form. Zero eigenvalues for the powers give only a finite initial transient. A component contributing to the pair $z=b,w=-c$ must have $b_C\ge b$ and $c_C\le c$, so both are equalities by maximality. Its coefficient is a strictly positive constant. Indeed the two normalized limits on $C$ are nonzero and nonnegative, with the strictly positive middle factor between them. The leading terms have no polynomial growth.

Distinct pairs in this expansion are independent over polynomial coefficients. First separate the bases $z$ by applying powers of the forward shift minus each unwanted base, then separate the exponents $w$ by powers of differentiation minus each unwanted exponent. On the retained polynomial the corresponding operations are invertible since they have nonzero diagonal in degree order. Thus the pair must occur on the right, giving $(b,c)=(\lambda_j,d_j)$. Each component is dominated by a maximal pair, proving the claim.

### B.3. Which projections are positive?

Set $d_7=\infty$. Work over the complex numbers and let $\mathcal E_j$ be the generalized eigenspace of $\widehat{\mathcal A}$ at $\lambda_j$. Its spectral projection $\widehat S_j$ is a real polynomial in $\widehat{\mathcal A}$. Prescribe 1 modulo the full power of the factor at $\lambda_j$ in the minimal polynomial and 0 modulo each other factor. These factors are coprime, and conjugate conditions agree. By B.1 this projection induces the reference projection $S_j$ onto all modes at $j'$.

Split $\mathcal E_j=G_j\oplus D_j$ according to components $C$ with $c_C<d_{j+1}$ and $c_C\ge d_{j+1}$, respectively. A component contributing to $G_j$ has $b_C\ge\lambda_j$. The claim in B.2 forces $b_C=\lambda_j$ and $c_C\ge d_j$, since the index dominating it must be exactly $j$. Let $\widehat Z_j$ be $\widehat S_j$ on these components and zero elsewhere. This matrix is nonnegative. On the retained components it equals the limit of $(\widehat{\mathcal A}/\lambda_j)^n$. Its image $G_j$ has a basis of nonnegative vectors with disjoint supports, one per retained irreducible block of spectral radius $\lambda_j$. We do **not** yet know whether $\widehat Z_j$ induces $S_j$.

On $\mathcal E_j$ consider

$$
            B_j(t)=\widehat S_j\widehat M_t\widehat S_j
                    \big|_{\mathcal E_j}.
$$

It preserves both summands. On $\widehat S_j W^+$ it induces the action on the waiting copy $j'$ via the restriction of $\Phi$. Thus its characteristic polynomial contains the factors for all $r_j$ reference modes there, with multiplicity, where $r_j=5$ at a center and $r_j=1$ at a leaf. On $D_j$ its norm is $O(e^{-d_{j+1}t})$ by B.2, with $D_6=0$. All reference decay rates at $j'$ are strictly below $d_{j+1}$ since $d_j+4a_j\le2d_j<d_{j+1}$ at centers. For all sufficiently large $t$ every reference eigenvalue must therefore occur on $G_j$, with its full multiplicity. In particular $\dim G_j\ge r_j$.

Choose $t_0$ so the preceding separation of the **reference** eigenvalues from $D_j$ holds at all seven locations for $t\ge t_0$. If $\dim G_j=r_j$, the spectra of the two summands are disjoint for such $t$. More generally, suppose that for one $t\ge t_0$ the spectra of $B_j(t)$ on $G_j$ and $D_j$ are disjoint. Polynomial interpolation on $B_j(t)$, again including generalized eigenspaces, gives identity on $G_j$ and zero on $D_j$. Composing with $\widehat S_j$ on the full space gives precisely $\widehat Z_j$, and induces $S_j$ since the polynomial is identity on the reference modes. The same conclusion holds trivially when $D_j=0$. The interpolation does not require positive coefficients. Positivity of the resulting matrix came from its block limits.

**There is a fixed center $j$ where the two spectra overlap for every $t\ge t_0$.** In particular $D_j\ne0$ there. The common eigenvalue cannot be one of the reference modes because it occurs on $D_j$. To prove this, suppose each center admits one $t\ge t_0$ with disjoint spectra. The four choices may differ. Then all four $\widehat Z_j$ induce $S_j$. Between two adjacent waiting circles the operator $T$ pulls a function from $j'$ back to $i'$ with weight $a_i\lambda_j$ and with the angular shift of $i\to j$. The three moves are $i'\to i\to j\to j'$. Thus

$$
                 S_0 T S_1 T S_2 T S_3 T S_0
$$

divided by the product of its four weights is a rotation by $\alpha$ on $0'$ and zero elsewhere. The analogous nonnegative matrix using $\widehat Z_j,\widehat T$ is power bounded by B.1, since the stationary total of every positive power is $\pi_{0'}$. Yet its spectrum must include $e^{\mathrm i\alpha}$. This is impossible. In a block triangular decomposition some irreducible diagonal block would have this eigenvalue and spectral radius 1. Adding identity to that block gives a matrix with positive diagonal and a strictly positive eigenvector at its spectral radius by B.1. The same vector is a positive eigenvector of the block itself, whose eigenvalue must be 1 by diagonal scaling to constant row sum. This scaling makes the block stochastic, contradicting the maximum-modulus argument of Section 8.

**Where the overlap occurs in the finite chain.** Use the matrix $G$ of Section 9 before normalization. Diagonal similarity by the positive function of Section 11 preserves the supports, decompositions by components and eigenvalues used here. In the following calculation we use the names of the subspaces for their images in these coordinates. A vector $v$ computed before normalization corresponds to $v/H$ pointwise after normalization. Consider a pair of centers $l,h$ with $h=l+2$, using $l$ for the low center and $h$ for the high one in this paragraph. In these coordinates the long-time projection keeps just waiting states, since the main same-color blocks have row sums $-d_i$. On the copy $i'$ of either center, the return operator is

$$
          \lambda_i K_i
            \exp\!\big(t[(\gamma-d_i)P_i-\gamma I]\big)K_i ,
$$

where $K_i$ preserves the vertex pair and performs the flag update of Section 9.3. For $t>0$ this block is strictly positive by the full support of $P_i$. Its row sum is $\lambda_i e^{-d_i t}$. Thus $i'$ forms a component with $b_C=\lambda_i$ and $c_C=d_i$.

The flag function $u$ on each copy obeys $P_i u=0$ on identifying the copy with its host, whereas $K_lu=u$ and $K_hu=\beta u$. Its return eigenvalue is therefore

$$
                \lambda_l e^{-\gamma t}
                      = \lambda_h\beta^2 e^{-\gamma t}
$$

on both copies. At $t=0$ this places both flag vectors in $\mathcal E_l$. The low one belongs to $G_l$ and the high one to $D_l$, since $d_h>d_{l+1}$. For all $t>0$ their common eigenvalue survives compression by the spectral projection, and $\gamma>d_h$ places its decay beyond the visible rates at $l'$. The combination with coefficients $a_l,\beta a_h$ is exactly the function $N'$ of Section 8.2. This is how the construction maintains equality of the two color laws while combining directions from two different waiting copies.

### B.4. A return with just one orientation

Suppose now that $\dim G_j=5$ for **one** center $j$. We have its nonnegative $\widehat Z_j$ inducing $S_j$. The other center projections might be unavailable. To isolate a single directed edge, let $a$ denote the color of the waiting copies of 0 and 2, and $b$ the color of the other five copies. Write $\mathcal A_c=E_c\mathcal A E_c$ and form

$$
 \begin{aligned}
     U_2&=\lim_{n\to\infty}(\mathcal A_a/\lambda_2)^n,\\
     V_{23}&=\lim_{n\to\infty}U_2T(\mathcal A_b/\lambda_3)^n,\\
     V_{32}&=\lim_{n\to\infty}(\mathcal A_b/\lambda_3)^n T U_2 .
 \end{aligned}
$$

The first limit is $S_2$ since $\lambda_0<\lambda_2$. A single $T$ connects $2'$ only with $1'$ and $3'$, and $\lambda_1<\lambda_3$. Thus the next two limits keep just the indicated edge, including its weight. The larger leaf multipliers never enter these products. Obtain nonnegative matrices inducing the limits by B.1, first taking a convergent subsequence for $U_2$, then using this fixed lift for the products defining the two $V$'s. We only bound the products, since the powers involving $\mathcal A_b$ alone grow.

Take the product with $S_j$ at each end and four steps in between. Use $V_{23}$ or $V_{32}$ for the indicated edge and $T$ for every other step. In the walks below indices stand for waiting copies, and a star allows any intermediate copy.

- From 0 use $0\to \ast\to 2\to 3\to 0$.
- From 1 use $1\to 2\to 3\to \ast\to 1$.
- From 2 use $2\to 3\to \ast\to \ast\to 2$.
- From 3 use $3\to 2\to \ast\to \ast\to 3$.

For instance the first product is $S_0 T T V_{23} T S_0$. A walk through a leaf would have to visit 0 on both sides of that leaf, leaving too few steps to use the indicated edge and close. There is exactly one full lap, forward in the first three cases and backward in the fourth. All other closed walks on the square have zero net rotation. There is one such walk in each of the first two cases and three in each of the last two. Equivalently, for the last two cases the remaining three steps can reverse the given step with a two-step detour, or complete the circuit.

The weight of a closed walk is the product of $a_i\lambda_i$ over its four departure indices, counted with multiplicity. After division by the total weight the operator is, on $j'$,

$$
                        (1-p)I+p\,\mathcal R_{\pm\alpha},
              \qquad (\mathcal R_\theta f)(x)=f(x+\theta).
$$

It is zero off $j'$. The fractions $p$ in order are $1/257,1/385,1/98945,1/98945$. For example from 0 the two choices of intermediate index have weights in the ratio $(a_1\lambda_1)/(a_3\lambda_3)=1/256$.

The lifted product is nonnegative, power bounded by B.1 and maps into $G_j$ because its left factor is $\widehat Z_j$. Every nonzero eigenvalue must occur on this image space. In the disjoint nonnegative basis of $G_j$ the restriction is a nonnegative matrix of order five, since a nonnegative vector in this span has nonnegative coefficients. The **second** harmonic of the reference rotation, taking a conjugate if needed, forces an eigenvalue

$$
              1-p+p e^{\mathrm i\beta},\qquad
              \beta=2\pi(3-2\sqrt2)\in(0,2\pi/5).
$$

Here $2\alpha=2\pi-\beta$, and $7/5<\sqrt2<3/2$.

### B.5. The eigenvalue sector and the count

For a power-bounded nonnegative matrix $M$ of order $m\ge3$, an eigenvalue $1-a+\mathrm i b$ with $a,b>0$ satisfies

$$
                              a/b\ge\tan(\pi/m).
$$

This is the classical sector bound. See Dmitriev and Dynkin, [On characteristic roots of stochastic matrices](https://www.mathnet.ru/eng/im3595), [summary, points 4 and 5](https://www.mathnet.ru/php/getFT.phtml?jrnid=im&option_lang=eng&paperid=3595&what=fullt#page=18). The chords out of 1 give the inequality at spectral radius 1. Their Theorem IX scales the region by the spectral radius, which is at most 1 here. The phase-type generator form is given in [Commault and Mocanu, Theorem 6, (27)](https://people.smp.uq.edu.au/YoniNazarathy/AMSIschool2016/CommaultMocanu_forAssignment.pdf#page=10), attributed there to Dmitriev and Dynkin and to O'Cinneide. We give a proof to make the dimension dependence explicit.

For $\eta>0$ put $u=\sum_{k\ge0}(1+\eta)^{-k}M^k1$. Then $Mu=(1+\eta)(u-1)$. Conjugating $M/(1+\eta)$ by the diagonal of $u$ gives a nonnegative matrix $B$ with row sums strictly below one. In the generator version just cited, $B-I$ has leading real part $\rho(B)-1$, where $\rho(B)$ denotes the spectral radius of $B$. The gap from the real part of the chosen eigenvalue is $\rho(B)-(1-a)/(1+\eta)\le(a+\eta)/(1+\eta)$ and the imaginary part is $b/(1+\eta)$.

For a direct argument take the convex hull of 0 and the complex coordinates of an eigenvector of $B$ for $\zeta=(1-a+\mathrm i b)/(1+\eta)$. Multiplication by $\zeta$ preserves inclusion in this hull since the rows are substochastic. The origin lies in the interior. Iterating any nonzero point gives directions either dense on the circle or equally spaced in a full cycle of at least three directions. Neither set can lie in a closed half-plane through 0.

List the $q\le m$ vertices counterclockwise, with radii $s_i$ and successive angular gaps $\theta_i\in(0,\pi)$. Rotate the picture so that vertex $i$ lies at $s_i>0$ on the real axis. The image $\zeta s_i$ lies on or to the left of the directed edge to $s_{i+1}e^{\mathrm i\theta_i}$. Taking the signed area gives

$$
        s_i/s_{i+1}\le\cos\theta_i+\frac{a+\eta}{b}\sin\theta_i .
$$

The right side is positive. Its logarithm is concave on the positivity interval in $(0,\pi)$ since the expression is a shifted cosine times a positive constant. Take logarithms, sum around the polygon and use Jensen's inequality with $\sum_i\theta_i=2\pi$. This gives

$$
                1\le \cos(2\pi/q)+\frac{a+\eta}{b}\sin(2\pi/q).
$$

Hence $(a+\eta)/b\ge\tan(\pi/q)\ge\tan(\pi/m)$. Send $\eta$ to zero. The eigenvalue in B.4 has $a/b=(1-\cos\beta)/\sin\beta=\tan(\beta/2)<\tan(\pi/5)$, a contradiction.

Therefore every center has $\dim G_j\ge6$. For $\mathcal E=\bigoplus_{j=0}^6\mathcal E_j$ we have

$$
           \dim\mathcal E\ge 4\cdot6+3\cdot1+1=28,
$$

using the leaves and at least one nonzero $D_j$ from B.3. The operator $\widehat{\mathcal A}$ is invertible on $\mathcal E$, which is consequently contained in the image of $\widehat P$. On the other hand $\widehat P\widehat F\widehat P=0$, since this nonnegative product induces zero and has zero stationary total. Thus $\widehat F$ maps $\mathcal E$ into $\ker\widehat P$. Its restriction to $\mathcal E$ is injective by $\widehat{\mathcal A}=\widehat P\widehat F^2\widehat P$. Since $\widehat P$ is a projection, $\mathcal E$ and $\widehat F\mathcal E$ intersect only at zero and $N\ge2\dim\mathcal E\ge56$. The minimal state count between this bound and the explicit construction in Section 11 remains undetermined.

## Appendix C. What one-way edges allow

The reciprocity assumption in Section 8 matters even for the dimension of the predictions. We give a finite irreducible realization of the entire law with $\dim W^+=46$. It necessarily has a one-way edge and therefore infinite entropy production in our convention. This is a different construction from the finite chain in Sections 8–11. The dimension counts linearly independent predictions. We leave the size of this one-way construction unspecified.

### C.1. Realizing predictions directly

Choose finitely many real linear functionals $y$ on $V$ with $y(1)=1$, each supported on a single color. Require that for one common $s>0$ each $y(I+sQ)$ is a convex combination of the chosen functionals. Put the combination weights in a stochastic matrix $P_\ast$ and write $J_\ast f(y)=y(f)$. Then

$$
          P_\ast J_\ast=J_\ast(I+sQ),\qquad
          Q_\ast=(P_\ast-I)/s,\qquad Q_\ast J_\ast=J_\ast Q.
$$

The middle formula defines a generator. The cone generated by the chosen rows is invariant under right multiplication by $E_c(I+sQ)$ for each color, since $yE_c$ is either $y$ or zero. This is the row version of the finite cone method in Section 12.3, applied to an auxiliary step.

The conversion to continuous time is ordinary uniformization. In [Whitt, Section 3.4, (3.29)–(3.30)](https://www.columbia.edu/~ww2040/3106F13/CTMCnotes121312.pdf#page=17) set $\lambda=1/s$ and $\widetilde P=P_\ast$. Then $\lambda$ dominates every exit rate of $Q_\ast$ and

$$
       e^{tQ_\ast}=e^{-t/s}\sum_{k\ge0}
                     \frac{(t/s)^k}{k!}P_\ast^k.
$$

Applying this identity to $J_\ast$ gives $e^{tQ_\ast}J_\ast=J_\ast e^{tQ}$ for every $t\ge0$. The convexity requirement concerns $I+sQ$, while the actual observation at spacing $s$ uses $e^{sQ}$. The former is used inside the Poisson sum, with $s$ chosen independently of the observation gaps.

Restrict to any closed irreducible class. The intertwining and the color identities still hold, and its stationary row $\mu$ satisfies $\mu J_\ast Q=0$ and $\mu J_\ast1=1$. By Section 2 this makes $\mu J_\ast$ the reference stationary functional. Word probabilities agree at all times. The conditional future vectors are evaluations by $J_\ast$, so their span has dimension at most 46. Section 4 gives the reverse inequality. By Section 8 the class cannot have reciprocal edges. Taking the stationary time reverse gives an example with $\dim W^-=46$ since the reference color law is reversible.

### C.2. A set of admissible angular moments

For $z\in\mathbb C^2$ let $\mathcal Y_i(z)$ be the functional supported at center $i$ that evaluates the constant and uses the two coordinates of $z$ for its complex modes as in Section 8.1. Write $\mathcal Y_{i'}(z)$ for the corresponding copy. Let

$$
   K_\circ=\operatorname{conv}\{(e^{\mathrm i x},e^{2\mathrm i x}):0\le x<2\pi\}.
$$

This is a compact convex set in real dimension four. Its interior contains the origin and the three return moments $y_j$ of Section 9.3. Indeed a supporting plane through one of these averages would, by positivity almost everywhere of the averaging density, contain the whole curve. This contradicts Fourier independence. For a closed unit ball $\mathbb B$ choose $b>0$ with $b\mathbb B\subset K_\circ$. For a small fixed $\epsilon>0$ put

$$
                K=(1-\epsilon)K_\circ+\epsilon b\mathbb B .
$$

Thus $K\subseteq K_\circ$ and the three return moments stay in its interior, since $(1-\epsilon)K_\circ\subseteq K$. All affine leaf rates are nonnegative on $K$. The two choices of rotation $S$ in Section 8.1 preserve $K$.

Two facts will let us use a finite polytope inside $K$.

- For each center $i$, for all sufficiently small $\sigma\ge0$ and all sufficiently small $t>0$ we have

  $$
             [I+t(a_i D+\sigma I)]K+c t\mathbb B\subseteq K
  $$

  with a common $c>0$. The heat operator on moments $e^{ta_iD}$ preserves inclusion in $K_\circ$ by averaging rotations with the wrapped normal law. It maps $\mathbb B$ into $e^{-ta_i}\mathbb B$, leaving clearance $\epsilon b(1-e^{-ta_i})$. Replacing the exponential by $I+t a_iD$ costs $O(t^2)$ uniformly on $K$. The extra term costs at most $t\sigma\max_K |z|$. This proves the assertion.
- For $0<q<1$, the map $C_q(S)=q S+(1-q)I$ sends $K$ a positive distance inside itself. It maps $K_\circ$ into itself by convexity. On the ball the operator norm is strictly below 1 since neither diagonal entry of $S$ is 1. The same holds for $S^{-1}$.

### C.3. Passing to the other pair

Within a color pair write $i$ for the low center and $j$ for the high one. Use $(i,j)=(0,2)$ or $(1,3)$ as in Section 8.1. We allow the mixed functional

$$
               \mathcal Y(z,w)=\tfrac12\big(\mathcal Y_i(z)+\mathcal Y_j(w)\big)
$$

and its waiting copy $\mathcal Y'(z,w)$. The opposite pair is denoted by $+$. Let $q=a_i/(a_i+a_j)$ and let $q_+$ denote the corresponding fraction in the other pair. The two fractions are $1/25$ in the red pair and $1/17$ in the blue pair.

Consider just the terms of $F$ along the square. From $\mathcal Y_i(z)$ they give $2a_i\mathcal Y_+(S z,z)$, and from $\mathcal Y_j(w)$ they give $2a_j\mathcal Y_+(w,w)$. From $\mathcal Y(z,w)$ the result is $(a_i+a_j)\mathcal Y_+(M(z,w))$, where

$$
       M(z,w)=\big(q S z+(1-q)w,\ q z+(1-q)w\big).
$$

The return uses $M_+$ with $S^{-1}$ and $q_+$. Direct substitution gives

$$
 \begin{aligned}
      M_+(S z,z)&=\big(z,\ C_{q_+}(S)z\big),\\
      M_+ M(z,w)&=\big(q z+(1-q)C_{q_+}(S^{-1})w,\quad
                         q C_{q_+}(S)z+(1-q)w\big).
 \end{aligned}
$$

In the second line each component lies a fixed positive distance inside $K$ for all $z,w\in K$, by C.2 and convexity. In the first line the second component has this property and the first returns to the original point exactly.

### C.4. Accounting for different exit rates

Use $L$ for the same-color generator block of Section 3. Let $g=d_j-d_i>0$. Choose $0<\theta<1$ close enough to 1 that $\sigma=g(1-\theta)$ is small enough for C.2 in both pairs. Take $s>0$ sufficiently small, in particular $s\max_v d_v<1$. On a single center

$$
      \mathcal Y_i(z)(I+sL)=(1-sd_i)\,
               \mathcal Y_i\left(z+\frac{s a_i D z}{1-sd_i}\right)
$$

and the same formula holds at $j$. On a mixed functional we have

$$
 \begin{aligned}
    \mathcal Y(z,w)(I+sL)
       &= (1-sd_j)\mathcal Y(z',w')+\tfrac12 s g\,\mathcal Y_i(\theta z),\\
    z' &= z+\frac{s}{1-sd_j}\big(a_iD z+g(1-\theta)z\big),\\
    w' &= w+\frac{s}{1-sd_j}a_jD w .
 \end{aligned}
$$

Here $\theta z$ multiplies both angular coordinates by $\theta$ because the evaluation is affine in the pair. The low mass is $(1-sd_j+s g)/2=(1-sd_i)/2$ and twice its unnormalized angular moment is $(1-sd_i)z+s a_i D z$. The high mass and unnormalized angular moment are those of the single high center divided by two. With $s$ fixed as above, all destination coordinates lie uniformly inside $K$ by C.2, including $\theta z$ because $0$ is interior. At a leaf or waiting copy $I+sL$ only multiplies the functional by the positive Euler coefficient $1-sd_v$ or $1-s$, respectively.

### C.5. Finite closure

Now take the convex hull $\mathcal P$ of a sufficiently fine finite net in $K$. It contains the three return moments and all coordinates shown to be uniformly interior in C.3–C.4. Indeed the support functions of $\mathcal P$ and $K$ differ on unit normals by at most the net radius. A point with a larger interior clearance cannot be separated from $\mathcal P$.

Choose the following finite list on the main centers, with $x,y$ ranging over vertices of $\mathcal P$.

- In each pair take $\mathcal Y_i(x),\mathcal Y_j(x)$ and $\mathcal Y(x,y)$.
- For each direction of travel add the destinations $\mathcal Y_+(Sx,x)$ and $\mathcal Y_+(M(x,y))$ in the opposite pair.

Add their waiting copies and the six singleton evaluations. A coordinate in $\mathcal P$ can be used by convex combination. The same holds for a pair of coordinates in $\mathcal P\times \mathcal P$ by multiplying the two sets of weights.

All square destinations are now available. Those from the first group are on the list and those from the second group return to $\mathcal P\times \mathcal P$ by C.3. In every mixed functional the low coordinate belongs to $K$ and the high one to $\mathcal P$, since the latter is either an original vertex or a convex combination of two vertices. The terms for jumps to the waiting rooms are therefore available as well. For a mixed functional they are

$$
               \lambda_i\mathcal Y'(z,w)
                +\frac{\lambda_j-\lambda_i}{2}\mathcal Y_{j'}(w).
$$

Expanding gives weights $\lambda_i/2,\lambda_j/2$ on the two copies. For single centers and leaves use their own copies directly. Each waiting functional returns to its corresponding main functional with weight 1. For the leaf terms from 0 use $a_0 b_k(z)/6$ for leaf $k$, with half this weight in the mixture. Return from leaf $k$ at $v=3+k$ uses $a_v\mathcal Y_0(y_k)$, available since $y_k\in \mathcal P$.

These terms account for $F$. Multiply them by $s$ and add C.4 to obtain $y(I+sQ)$ on each row. All coefficients are nonnegative and sum to 1 by evaluating on the constant. This proves C.1. The mixing of locations used here respects the two colors. It would fail to respect the separate location reports in Section 11.
