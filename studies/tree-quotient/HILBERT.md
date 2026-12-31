# The posterior gap is equivalent to a Hilbert space condition

[Divergence symmetry](RECIPROCITY.md) · [The integer consequence](CHARGES.md)

## 1. An equivalence

Let $`\mu`$ be symmetric, finitely supported and generating. Use the full Poisson boundary with $`\nu_x=x_*\nu`$ and the two-value hypothesis $`d\nu_{xs}/d\nu_x\in\{q,1/q\}`$, $`q>1`$, on steps. Set $`p=1/(q+1)`$, $`u=1-2p`$ and $`A_e=\{d\nu_{xs}/d\nu_x=q\}`$ for $`e=(x,xs)`$. Define the response matrix indexed by all directed edges,
```math
                   R(e,b)=\frac{\nu_{yt}(A_e)-\nu_y(A_e)}u,
                      \qquad b=(y,yt).
```
By [reciprocity](RECIPROCITY.md) this matrix is symmetric with diagonal one, and
```math
          R(e,b)=\frac{\mathrm{Cov}_{\nu_x}(\mathbf1_{A_e},\mathbf1_{A_b})}
                             {p(1-p)}.\qquad\text{(1)}
```
The reference probability in this formula depends on the row, so positivity is not immediate.

**Theorem.** The following are equivalent.

1. For every $`e,z`$, $`\nu_z(A_e)\notin(p,1-p)`$.
2. Every finite submatrix on equal row and column lists of $`R`$ is positive semidefinite.
3. The function $`(x,y)\mapsto D(\nu_x\Vert\nu_y)`$ is a squared Hilbert distance.

Under any of these conditions $`q`$ is an integer by [the finite-carrier reduction](CHARGES.md).

To see the equivalence of 2 and 3, pair zero-mass combinations of the $`\nu_x`$ with the same combinations of their log densities. The resulting bilinear form on point differences is symmetric by [reciprocity](RECIPROCITY.md). Its value on a point difference with itself is twice the divergence, and its matrix on the generating edge differences is $`2u\log q`$ times $`R`$. Positivity is exactly the existence of a Hilbert realization, by quotienting out null vectors and completing. Conversely the inner products of such differences are determined by the squared distances by polarization.

## 2. From the gap to positivity

Assume 1. Take a finite list of edges. By [the wall argument](WALLS.md#3-a-finite-cut-on-a-possibly-infinite-quotient) different commensurability classes have zero cross entries in $`R`$. Within one class intersect the finitely many oriented stabilizers, calling the result $`H`$. On $`H\backslash G`$ every one of the selected cuts $`\sigma_A=\mathbf1_{\{\nu_z(A)\ge1-p\}}`$ has finite edge support for its gradient. As in that argument $`df_A`$, with $`f_A(z)=\nu_z(A)`$, is the harmonic projection of $`d\sigma_A`$.

In particular for any two selected orientations $`A,B`$,
```math
    \langle df_A,df_B\rangle=\langle df_A,d\sigma_B\rangle
                               =u R(A,B)\|d\sigma_B\|^2.
```
We write $`R(A,B)`$ for the entry of the corresponding edges. The last equality uses the full change of side only on edges with orientation $`B`$ or its reverse. The two nonzero squared cut norms for $`A,B`$ must agree if $`R(A,B)\ne0`$, by symmetry. Therefore the displayed formula also holds with the product of the two cut norms in place of the last factor. This is a Gram representation after rescaling, proving 2.

## 3. From positivity to an operator potential

Assume 2. Represent $`R`$ by unit vectors $`v_e`$ in a real Hilbert space with dense algebraic span $`V`$. Simultaneous translation preserves $`R`$, so it gives orthogonal operators $`\pi_g`$ with $`\pi_g v_e=v_{ge}`$. Write $`v_s=v_{(1,s)}`$. On $`V`$ define a linear map to centered boundary functions by
```math
                         F_{v_e}=\frac{\mathbf1_{A_e}-\nu(A_e)}u .
```
It is well defined. Its change in mean over any edge $`b`$ is $`\langle v_e,v_b\rangle`$. A relation among these vectors thus gives a centered function with mean zero under every translate of $`\nu`$, hence a zero function by martingale convergence to the boundary observation. All finite linear combinations give bounded functions.

Put $`c=u^2/[p(1-p)]`$, let $`P`$ denote the finite-rank positive operator and $`\mathcal L`$ the averaging map
```math
        P=c\sum_s\mu(s)v_s v_s^*,\qquad
        \mathcal L A=\sum_s\mu(s)\pi_s A\pi_s^* .
```
The covariance form $`B(v,w)=c\int F_v F_w\,d\nu`$ on $`V`$ satisfies
```math
 \begin{aligned}
                 B(v_s,w)&=\langle v_s,w\rangle,
                 \\ B(v,v)&=\lim_{n\to\infty}\langle v,B_n v\rangle,
         \qquad B_n=\sum_{j=0}^{n-1}\mathcal L^j P .
 \end{aligned}\qquad\text{(2)}
```
The first equality is (1). For the second take the variance of the martingale $`\nu_{X_j}(F_v)`$ over the right walk. Its increment on a step $`s`$ from $`x`$ is $`\langle v,\pi_x v_s\rangle`$, and its limit is $`F_v`$ of the boundary point. Orthogonality of differences gives exactly the sum. Thus $`B=P+\mathcal L B`$ as forms on $`V`$.

## 4. Boundedness before using a spectral cutoff

We first prove $`B\le4I`$ without assuming that its trace or norm is finite. For a nonnegative form $`S`$ on $`V`$ define $`R_S`$ by
```math
      \langle v,R_S v\rangle
            =\sup_{w\in V}\{2\langle v,w\rangle-\|w\|^2-S(w,w)\}.
```
This is a bounded positive operator at most $`I`$. The supremum is the squared norm of the functional induced by $`v`$ on the completion for $`\|w\|^2+S(w,w)`$, so is quadratic. Averaging the form inside the supremum can only decrease it compared with averaging the separate suprema. Orthogonal translations preserve $`V`$. Hence
```math
              \mathcal L R_B\ \ge\ R_{\mathcal L B}=R_{B-P}.
```
On the span of the finitely many $`v_s`$, $`B`$ is $`I`$ and there are no cross terms with its orthogonal complement by (2). Also $`0\le P\le I`$ there since $`B-P\ge0`$. On this span $`R_{B-P}-R_B=(2I-P)^{-1}-I/2\ge P/4`$, and on its complement the difference vanishes. Consequently
```math
                    I-R_B\ge P/4+\mathcal L(I-R_B).
```
Iteration gives $`I\ge B_n/4`$ for every $`n`$. Thus $`B`$ extends to a bounded positive operator with $`B_n\uparrow B`$ strongly. The variance identity (2) holds on the entire Hilbert space by continuity.

## 5. The sharp cutoff, including infinite trace

Let $`D_n=(B_n-I)_+`$, $`D=(B-I)_+`$. All $`B_n,D_n`$ have finite rank, and $`D_n\to D`$ strongly by bounded continuous functional calculus on $`[0,4]`$. Use symmetry of the step law. For finite-rank self-adjoint $`A`$ and $`A'=\pi_s A\pi_s^*`$, one has
```math
   \|(A-I)_+-(A'-I)_+\|_{\rm HS}^2
      \le \mathrm{Tr}\big[((A-I)_+-(A'-I)_+)(A-A')\big].
```
In the two eigenbases this is the scalar increasing $`1`$-Lipschitz inequality, weighted by squared overlaps. Apply it to $`B_n`$ and average to get
```math
 \begin{aligned}
 \tfrac12\sum_s\mu(s)\|D_n-\pi_sD_n\pi_s^*\|_{\rm HS}^2
   &\le\mathrm{Tr} D_n(B_n-\mathcal L B_n)
   \\ &=\mathrm{Tr}\,D_n(P-\mathcal L^n P)
      \le\mathrm{Tr} D_n P \longrightarrow0 .
 \end{aligned}
```
The last limit follows because $`Bv_s=v_s`$. Therefore $`D`$ commutes with the translations, and kills all $`v_s`$. Their translates span a dense space, so $`D=0`$. This gives $`B\le I`$.

It follows that $`c\mathrm{Var}_{\nu} F_{v_e}\le1`$ for every edge, also after any translation of that edge. In other words
```math
                     \nu_z(A_e)(1-\nu_z(A_e))\le p(1-p).
```
This is condition 1. $`\square`$

The proof is a stationary group version of the [covariance cutoff for clocks](../equilibrium-clock/STOPPING.md), with a different treatment of infinite dimension. It establishes a criterion, not unconditional positivity of the form.
